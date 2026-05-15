"""
SRF Code Aster Agent - Pipeline end-to-end.

Uso:
    python3 run_srf_agent.py --dxf seccion.dxf --xlsx propiedades.xlsx \\
                             --out ./resultados --case-name miproyecto \\
                             [--f-list "1.0,1.1,1.2,..."] \\
                             [--non-associated]

Flujo:
    1. Parsea DXF -> geometria por estrato
    2. Parsea Excel -> propiedades por estrato
    3. Construye malla multi-estrato con gmsh
    4. Genera .comm + .export para Code Aster
    5. Ejecuta SRF en Docker
    6. Postproceso: curva FS + dashboard
"""
import argparse
import json
import os
import subprocess
import sys

# scripts del agente
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from parse_dxf import parse_dxf
from parse_excel import parse_excel
from build_mesh import build_mesh
from build_comm import build_comm


EXPORT_TEMPLATE = """P actions make_etude
P mode interactif
P version stable
P time_limit 1800
P memory_limit 4096
P ncpus 2
P mpi_nbcpu 1
P mpi_nbnoeud 1
P consbtc oui
P soumbtc oui

A memjeveux 512.0
A tpmax 1800

F comm /work/{comm_name} D 1
F unv  /work/{unv_name}  D 19
F mess /work/{mess_name} R 6
"""


RUN_SH_TEMPLATE = """#!/bin/bash
set -e
CASE_DIR="{case_dir}"
IMAGE="renumics/code-aster:latest"
docker run --rm --platform linux/amd64 \\
    -v "$CASE_DIR":/work \\
    -w /work \\
    "$IMAGE" \\
    bash -lc "
        export PATH=/opt/salome/V2016/tools/Code_aster_frontend-20160/bin:\\$PATH
        as_run /work/{export_name}
    " 2>&1 | tee "$CASE_DIR/srf_run.log"
ls -la "$CASE_DIR"/srf_results.txt 2>/dev/null || true
"""


def main():
    ap = argparse.ArgumentParser(description="SRF Code Aster Agent - pipeline end-to-end")
    ap.add_argument("--dxf", required=True, help="DXF con geometria por estrato")
    ap.add_argument("--xlsx", required=True, help="Excel con propiedades por estrato")
    ap.add_argument("--out", required=True, help="Directorio de salida")
    ap.add_argument("--case-name", default="caso", help="Nombre del caso")
    ap.add_argument("--f-list", default=None,
                    help="Coma-separada (1.0,1.1,1.2,...). Default: 1.0..2.0")
    ap.add_argument("--lc-near", type=float, default=1.5)
    ap.add_argument("--lc-far", type=float, default=4.0)
    ap.add_argument("--f-base", type=float, default=0.5,
                    help="Factor base (corrida inicial con material reforzado)")
    ap.add_argument("--non-associated", action="store_true",
                    help="Usar ANGDIL=0 (Mohr-Coulomb no asociado)")
    ap.add_argument("--no-run", action="store_true",
                    help="Solo generar archivos, no correr Docker")
    args = ap.parse_args()

    out_dir = os.path.abspath(args.out)
    os.makedirs(out_dir, exist_ok=True)

    # ============================================================
    # 1) Parse DXF
    # ============================================================
    print("\n" + "=" * 60)
    print("[1/6] PARSE DXF")
    print("=" * 60)
    dxf_data = parse_dxf(args.dxf)
    print(f"  {dxf_data['metadata']['n_estratos']} estratos: "
          f"{dxf_data['metadata']['estratos']}")
    bbox = dxf_data["metadata"]["bbox"]
    print(f"  bbox: {bbox['Lx']:.1f} x {bbox['Ly']:.1f} m")

    # ============================================================
    # 2) Parse Excel
    # ============================================================
    print("\n" + "=" * 60)
    print("[2/6] PARSE EXCEL")
    print("=" * 60)
    xlsx_data = parse_excel(args.xlsx)
    print(f"  {len(xlsx_data['estratos'])} estratos en propiedades:")
    for e in xlsx_data["estratos"]:
        tag = " [ELASTIC]" if e.get("is_elastic") else ""
        print(f"    {e['horizonte']}: c'={e.get('c_kpa')} kPa, "
              f"phi'={e.get('phi_deg')}°, gamma={e.get('gamma_kn_m3')} kN/m³{tag}")

    # Cross-check
    dxf_set = set(dxf_data["metadata"]["estratos"])
    xlsx_set = {e["horizonte"] for e in xlsx_data["estratos"]}
    missing = dxf_set - xlsx_set
    extra = xlsx_set - dxf_set
    if missing:
        print(f"\n  [WARN] Estratos en DXF sin propiedades en Excel: {missing}")
    if extra:
        print(f"  [WARN] Estratos en Excel no presentes en DXF: {extra}")

    # ============================================================
    # 3) Build mesh
    # ============================================================
    print("\n" + "=" * 60)
    print("[3/6] BUILD MESH")
    print("=" * 60)
    mesh_info = build_mesh(dxf_data["estratos"], dxf_data["terreno"], out_dir,
                           name=args.case_name,
                           lc_near=args.lc_near, lc_far=args.lc_far)

    # ============================================================
    # 4) Generate .comm and .export
    # ============================================================
    print("\n" + "=" * 60)
    print("[4/6] GENERATE .comm + .export")
    print("=" * 60)
    f_list = None
    if args.f_list:
        f_list = [float(x.strip()) for x in args.f_list.split(",")]

    comm_path = os.path.join(out_dir, f"srf_{args.case_name}.comm")
    build_comm(xlsx_data["estratos"],
               case_name=args.case_name,
               f_list=f_list,
               f_base=args.f_base,
               out_path=comm_path,
               use_associated=(not args.non_associated))

    # .export
    comm_name = os.path.basename(comm_path)
    unv_name = f"{args.case_name}.unv"
    mess_name = f"srf_{args.case_name}.mess"
    export_name = f"srf_{args.case_name}.export"
    export_path = os.path.join(out_dir, export_name)
    with open(export_path, "w") as f:
        f.write(EXPORT_TEMPLATE.format(
            comm_name=comm_name, unv_name=unv_name, mess_name=mess_name))
    print(f"  [OK] .export: {export_path}")

    # run_srf.sh
    run_sh = os.path.join(out_dir, "run_srf.sh")
    with open(run_sh, "w") as f:
        f.write(RUN_SH_TEMPLATE.format(case_dir=out_dir, export_name=export_name))
    os.chmod(run_sh, 0o755)
    print(f"  [OK] run_srf.sh: {run_sh}")

    # ============================================================
    # 5) Execute Code Aster (opcional)
    # ============================================================
    if args.no_run:
        print("\n[5/6] SKIPPED (--no-run)")
        print(f"\nPara correr: bash {run_sh}")
        return

    print("\n" + "=" * 60)
    print("[5/6] RUN CODE ASTER (Docker)")
    print("=" * 60)
    print(f"  Comando: bash {run_sh}")
    proc = subprocess.run(["bash", run_sh])
    if proc.returncode != 0:
        print(f"\n[ERROR] as_run exit code {proc.returncode}")
        sys.exit(1)

    # ============================================================
    # 6) Postproceso
    # ============================================================
    print("\n" + "=" * 60)
    print("[6/6] POSTPROCESO")
    print("=" * 60)
    results_txt = os.path.join(out_dir, "srf_results.txt")
    if not os.path.exists(results_txt):
        print(f"  [WARN] {results_txt} no encontrado")
        return

    with open(results_txt) as f:
        print(f.read())


if __name__ == "__main__":
    main()
