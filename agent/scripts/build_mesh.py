"""
Mallador multi-estrato con gmsh para SRF Code Aster.

Toma los poligonos de estratos (de parse_dxf) y construye:
  - Superficie por estrato (group_ma 'SUELO_<NOM>')
  - Bordes nombrados: BASE, IZQ, DER, TERRENO
  - Interfaces entre estratos (group_ma 'IFACE_<A>_<B>') si se desea

Salida: .med (MED 4.x para meshio) y .unv (Aster-compatible via PRE_IDEAS)
"""
import argparse
import os
import sys
import math
import numpy as np
import gmsh
from shapely.geometry import Polygon, LineString, Point
from shapely.ops import unary_union

# importamos el parser del mismo paquete
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_dxf import parse_dxf


def _simplify_polygon(poly, tol):
    """Reduce vertices manteniendo la geometria (Douglas-Peucker)."""
    if tol <= 0:
        return poly
    return poly.simplify(tol, preserve_topology=True)


def _safe_decimate_ring(coords, target_npts=80, min_npts=20):
    """Mantiene aprox 'target_npts' puntos sin perder forma."""
    if len(coords) <= target_npts:
        return coords
    step = max(1, len(coords) // target_npts)
    out = coords[::step]
    if out[-1] != coords[-1]:
        out.append(coords[-1])
    return out


def build_mesh(estratos_dict, terreno_line, out_dir, *,
               name="seccion", lc_far=4.0, lc_near=1.5,
               simplify_tol=0.10, max_pts_per_ring=120,
               extend_left=10.0, extend_right=10.0, extend_bottom=5.0,
               verbose=True):
    """
    estratos_dict : ordenado de inferior a superior (o cualquier orden)
                    {nombre: shapely.Polygon}
    terreno_line  : shapely.LineString o None
    """
    os.makedirs(out_dir, exist_ok=True)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1 if verbose else 0)
    gmsh.model.add(name)

    # ---- bounding box global ----
    all_pts = []
    for poly in estratos_dict.values():
        all_pts.extend(list(poly.exterior.coords))
    xs = [p[0] for p in all_pts]
    ys = [p[1] for p in all_pts]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    # extension del dominio para BC lejanas
    xmin_ext = xmin - extend_left
    xmax_ext = xmax + extend_right
    ymin_ext = ymin - extend_bottom

    # Simplificar polygonos
    simple = {}
    for nombre, poly in estratos_dict.items():
        s = _simplify_polygon(poly, simplify_tol)
        if not s.is_valid:
            s = s.buffer(0)
        coords = list(s.exterior.coords)
        coords = _safe_decimate_ring(coords, target_npts=max_pts_per_ring)
        simple[nombre] = coords
        if verbose:
            print(f"  Estrato {nombre}: {len(coords)} pts (original {len(poly.exterior.coords)})")

    # ---- registrar puntos unicos ----
    pt_map = {}  # (x,y) -> gmsh point tag
    def gp(x, y, lc):
        key = (round(x, 4), round(y, 4))
        if key in pt_map:
            return pt_map[key]
        tag = gmsh.model.geo.addPoint(x, y, 0.0, lc)
        pt_map[key] = tag
        return tag

    # Lineas
    def gl(p1, p2):
        return gmsh.model.geo.addLine(p1, p2)

    # ---- procesar cada estrato como una curva cerrada ----
    surfaces = {}        # nombre estrato -> gmsh surface tag
    boundary_lines = {}  # nombre estrato -> [line tags]

    for nombre, coords in simple.items():
        pts = []
        for x, y in coords[:-1]:  # excluir el ultimo (que cierra)
            # tamano de malla local: mas fino cerca del centro de masas
            pts.append(gp(x, y, lc_near))
        lines = []
        for i in range(len(pts)):
            p1 = pts[i]
            p2 = pts[(i + 1) % len(pts)]
            lines.append(gl(p1, p2))
        loop = gmsh.model.geo.addCurveLoop(lines)
        surf = gmsh.model.geo.addPlaneSurface([loop])
        surfaces[nombre] = surf
        boundary_lines[nombre] = lines

    gmsh.model.geo.synchronize()

    # ---- grupos fisicos (a partir de los nombres reales) ----
    # SUELO_<NOM> por estrato
    for nombre, surf in surfaces.items():
        physical_name = f"SUELO_{nombre}"
        gmsh.model.addPhysicalGroup(2, [surf], name=physical_name)

    # Bordes globales: clasificar TODAS las lineas de TODOS los estratos
    # Las lineas internas (interfaces compartidas) las omitimos.
    # BASE = lineas cuyos 2 puntos estan en y = ymin
    # IZQ  = lineas cuyos 2 puntos estan en x = xmin
    # DER  = lineas cuyos 2 puntos estan en x = xmax
    # TERRENO = TODO el resto del borde externo (incluye cara inclinada del talud)
    tol = 0.5
    base_lines = []
    izq_lines = []
    der_lines = []
    terreno_lines = []

    # Detectar lineas internas (compartidas entre 2 estratos)
    line_count = {}
    for nombre, lines in boundary_lines.items():
        for ln in lines:
            line_count[ln] = line_count.get(ln, 0) + 1
    internal_lines = {ln for ln, c in line_count.items() if c > 1}

    # Diccionario: linea -> (x1,y1,x2,y2)
    line_coords = {}
    for ln_set in boundary_lines.values():
        for ln in ln_set:
            if ln in line_coords:
                continue
            ents = gmsh.model.getBoundary([(1, ln)], oriented=False)
            xs_ln = []; ys_ln = []
            for d, t in ents:
                x, y, z = gmsh.model.getValue(0, t, [])
                xs_ln.append(x); ys_ln.append(y)
            if len(xs_ln) == 2:
                line_coords[ln] = (xs_ln[0], ys_ln[0], xs_ln[1], ys_ln[1])

    for ln, (x1, y1, x2, y2) in line_coords.items():
        if ln in internal_lines:
            continue   # linea de interfaz entre estratos, no es borde
        # BASE: ambos puntos en ymin
        if abs(y1 - ymin) < tol and abs(y2 - ymin) < tol:
            base_lines.append(ln); continue
        # IZQ: ambos en xmin
        if abs(x1 - xmin) < tol and abs(x2 - xmin) < tol:
            izq_lines.append(ln); continue
        # DER: ambos en xmax
        if abs(x1 - xmax) < tol and abs(x2 - xmax) < tol:
            der_lines.append(ln); continue
        # Todo lo demas es TERRENO (superficie superior + talud inclinado)
        terreno_lines.append(ln)

    if base_lines:
        gmsh.model.addPhysicalGroup(1, base_lines, name="BASE")
    if izq_lines:
        gmsh.model.addPhysicalGroup(1, izq_lines, name="IZQ")
    if der_lines:
        gmsh.model.addPhysicalGroup(1, der_lines, name="DER")
    if terreno_lines:
        gmsh.model.addPhysicalGroup(1, terreno_lines, name="TERRENO")

    # ---- mallar ----
    gmsh.option.setNumber("Mesh.ElementOrder", 1)   # TRI3 estables para plasticidad
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMin", lc_near)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMax", lc_far)
    gmsh.model.mesh.generate(2)

    # ---- FUSIONAR nodos duplicados en las interfaces entre estratos ----
    # Esto es CRITICO: sin esto, los estratos se "tocan" pero no estan
    # conectados (nodos coincidentes en geometria pero indices distintos),
    # provocando singularidades de tension en las interfaces.
    n_before = len(gmsh.model.mesh.getNodes()[0])
    gmsh.model.mesh.removeDuplicateNodes()
    n_after = len(gmsh.model.mesh.getNodes()[0])
    if verbose:
        print(f"  removeDuplicateNodes: {n_before} -> {n_after} "
              f"({n_before - n_after} nodos fusionados)")

    # Exportar
    med = os.path.join(out_dir, f"{name}.med")
    unv = os.path.join(out_dir, f"{name}.unv")
    vtk = os.path.join(out_dir, f"{name}.vtk")
    gmsh.write(med)
    gmsh.write(unv)
    gmsh.write(vtk)

    n_nodes = len(gmsh.model.mesh.getNodes()[0])
    n_elems = sum(len(gmsh.model.mesh.getElementsByType(t)[0])
                  for t in [2])

    if verbose:
        print(f"\n[OK] Malla generada:")
        print(f"  nodos: {n_nodes}")
        print(f"  grupos: BASE={len(base_lines)}, IZQ={len(izq_lines)}, "
              f"DER={len(der_lines)}, TERRENO={len(terreno_lines)}")
        print(f"  surfaces: {list(surfaces.keys())}")

    info = dict(
        med=med, unv=unv, vtk=vtk,
        n_nodes=n_nodes,
        estratos=list(surfaces.keys()),
        bbox=dict(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax),
    )

    gmsh.finalize()
    return info


# ----------------- CLI ----------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Mallador multi-estrato para SRF Code Aster")
    ap.add_argument("dxf")
    ap.add_argument("--out", default="./mesh_output", help="Directorio salida")
    ap.add_argument("--name", default="seccion", help="Nombre del caso")
    ap.add_argument("--lc-near", type=float, default=1.5)
    ap.add_argument("--lc-far", type=float, default=4.0)
    args = ap.parse_args()

    print(f"[1/3] Leyendo DXF: {args.dxf}")
    data = parse_dxf(args.dxf)
    print(f"      {len(data['estratos'])} estratos detectados")

    print(f"\n[2/3] Construyendo malla...")
    info = build_mesh(data["estratos"], data["terreno"], args.out,
                      name=args.name, lc_near=args.lc_near, lc_far=args.lc_far)

    print(f"\n[3/3] Listo.")
    for k, v in info.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
