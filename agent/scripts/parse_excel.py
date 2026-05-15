"""
Parser Excel para propiedades geomecánicas por horizonte.

Convencion:
  Hoja "Propiedades por horizonte" con columnas:
    Horizonte | Nombre | Descripción | γ (kN/m³) | c' (kPa) | φ' (°) | ψ (°) | E (MPa) | ν

  Hoja "Geometría sección" (opcional) con parejas Parametro/Valor.

Salida: dict con propiedades por estrato + geometria si esta presente.

Uso CLI:
    python3 parse_excel.py archivo.xlsx
"""
import argparse
import json
import os
import re
import sys

try:
    import openpyxl
except ImportError:
    print("Instalar openpyxl: pip3 install openpyxl"); sys.exit(1)


_FIELD_MAP = {
    "horizonte": "horizonte",
    "nombre": "nombre",
    "descripcion": "descripcion",
    "descripción": "descripcion",
    "gamma": "gamma_kn_m3",
    "γ": "gamma_kn_m3",
    "γ (kn/m³)": "gamma_kn_m3",
    "γ (kn/m3)": "gamma_kn_m3",
    "c'": "c_kpa",
    "c' (kpa)": "c_kpa",
    "c (kpa)": "c_kpa",
    "phi": "phi_deg",
    "φ": "phi_deg",
    "φ' (°)": "phi_deg",
    "φ'": "phi_deg",
    "psi": "psi_deg",
    "ψ": "psi_deg",
    "ψ (°)": "psi_deg",
    "ψ'": "psi_deg",
    "e (mpa)": "E_mpa",
    "e": "E_mpa",
    "ν": "nu",
    "nu": "nu",
}


def _norm(s):
    if s is None:
        return ""
    return str(s).strip().lower().replace("\n", " ").replace("  ", " ")


def _to_float(v, default=None):
    if v is None:
        return default
    try:
        return float(v)
    except Exception:
        return default


# ----------------- API ----------------------------------------------------
def parse_excel(xlsx_path):
    if not os.path.exists(xlsx_path):
        raise FileNotFoundError(xlsx_path)

    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    result = dict(estratos=[], geometria={}, notas=[], file=os.path.basename(xlsx_path))

    # 1) Hoja de propiedades por horizonte
    sheet_props = None
    for name in wb.sheetnames:
        if "propiedad" in name.lower() or "horizonte" in name.lower() or "material" in name.lower():
            sheet_props = wb[name]; break
    if sheet_props is None:
        sheet_props = wb[wb.sheetnames[0]]

    rows = list(sheet_props.iter_rows(values_only=True))
    if not rows:
        raise ValueError("Hoja de propiedades vacia")

    header = [_norm(c) for c in rows[0]]
    col_idx = {}
    for i, h in enumerate(header):
        key = _FIELD_MAP.get(h)
        if key is None:
            # busqueda parcial
            for k, v in _FIELD_MAP.items():
                if k in h:
                    key = v; break
        if key:
            col_idx[key] = i

    if "horizonte" not in col_idx:
        raise ValueError(f"Columna 'Horizonte' no encontrada. Headers: {header}")

    for row in rows[1:]:
        if all(c is None for c in row):
            continue
        d = {}
        for key, idx in col_idx.items():
            if idx < len(row):
                if key in ("horizonte", "nombre", "descripcion"):
                    d[key] = str(row[idx]).strip() if row[idx] is not None else ""
                else:
                    d[key] = _to_float(row[idx])
        if d.get("horizonte"):
            # Defaults sensatos
            d.setdefault("psi_deg", 0.0)
            d.setdefault("nu", 0.30)
            d.setdefault("E_mpa", 50.0)
            # marca bedrock elastico si c y phi son 0
            d["is_elastic"] = (
                (d.get("c_kpa") in (0, 0.0, None)) and
                (d.get("phi_deg") in (0, 0.0, None))
            )
            result["estratos"].append(d)

    # 2) Hoja de geometria
    sheet_geo = None
    for name in wb.sheetnames:
        if "geometr" in name.lower() or "section" in name.lower() or "secci" in name.lower():
            sheet_geo = wb[name]; break
    if sheet_geo is not None:
        for row in sheet_geo.iter_rows(values_only=True):
            if row and row[0] is not None:
                k = _norm(row[0])
                if len(row) > 1 and row[1] is not None:
                    v = _to_float(row[1], default=row[1])
                    result["geometria"][k] = v

    # 3) Notas
    for name in wb.sheetnames:
        if "nota" in name.lower() or "note" in name.lower() or "descrip" in name.lower():
            ws = wb[name]
            for row in ws.iter_rows(values_only=True):
                if row and row[0] is not None:
                    result["notas"].append(str(row[0]).strip())
            break

    return result


# ----------------- CLI ----------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Inspecciona Excel de propiedades geomecanicas")
    ap.add_argument("xlsx", help="Path al archivo XLSX")
    ap.add_argument("--out", help="JSON de salida (opcional)")
    args = ap.parse_args()

    data = parse_excel(args.xlsx)

    print(f"\n=== {data['file']} ===\n")
    print("ESTRATOS:")
    for e in data["estratos"]:
        tag = " [ELASTIC]" if e.get("is_elastic") else ""
        print(f"  [{e.get('horizonte','?')}]  {e.get('nombre','')}{tag}")
        print(f"        γ={e.get('gamma_kn_m3','?')} kN/m³   "
              f"c'={e.get('c_kpa','?')} kPa   "
              f"φ'={e.get('phi_deg','?')}°   "
              f"ψ={e.get('psi_deg',0)}°")
        print(f"        E={e.get('E_mpa','?')} MPa   ν={e.get('nu','?')}")

    if data["geometria"]:
        print("\nGEOMETRIA:")
        for k, v in data["geometria"].items():
            print(f"  {k}: {v}")

    if args.out:
        with open(args.out, "w") as f:
            json.dump(data, f, indent=2, ensure_ascii=False, default=str)
        print(f"\n[OK] {args.out}")


if __name__ == "__main__":
    main()
