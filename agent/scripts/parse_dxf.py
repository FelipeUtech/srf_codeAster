"""
Parser DXF para secciones geotécnicas multi-estrato.

Convencion:
  - Cada estrato es una polyline cerrada en su LAYER (ej: ESTRATO_I, ESTRATO_VI)
  - Tambien acepta HATCH boundaries (caso UTECH / Maceo-Susana)
  - CONTORNO: polylines de borde por estrato (opcional)
  - TERRENO: linea superior (puede ir abierta)

Salida: dict con un poligono shapely por estrato + bbox + metadata.

Uso CLI:
    python3 parse_dxf.py archivo.dxf [--out output.json]
"""
import argparse
import json
import os
import re
import sys
import numpy as np
import ezdxf
from shapely.geometry import Polygon, LineString, mapping
from shapely.ops import unary_union


# ----------------- helpers ------------------------------------------------
def _pts_from_lwpolyline(e):
    pts = [(p[0], p[1]) for p in e.get_points()]
    return pts


def _pts_from_hatch_path(path):
    out = []
    if hasattr(path, "vertices"):
        for v in path.vertices:
            out.append((float(v[0]), float(v[1])))
    elif hasattr(path, "edges"):
        for edge in path.edges:
            if hasattr(edge, "start"):
                out.append((float(edge.start[0]), float(edge.start[1])))
            if hasattr(edge, "end"):
                out.append((float(edge.end[0]), float(edge.end[1])))
    return out


def _close(pts, tol=1e-6):
    if not pts:
        return pts
    if (pts[0][0] - pts[-1][0]) ** 2 + (pts[0][1] - pts[-1][1]) ** 2 > tol * tol:
        pts.append(pts[0])
    return pts


def _normalize_horizon_name(layer_name):
    m = re.match(r"^ESTRATO[_\- ]?(.+)$", layer_name.strip(), re.IGNORECASE)
    if m:
        return m.group(1).upper()
    m = re.match(r"^(?:LAYER|CAPA|HZ|HORIZONTE)[_\- ]?(.+)$",
                 layer_name.strip(), re.IGNORECASE)
    if m:
        return m.group(1).upper()
    return layer_name.upper()


# ----------------- API ----------------------------------------------------
def parse_dxf(dxf_path):
    """Lee un DXF y devuelve los estratos como polígonos shapely."""
    if not os.path.exists(dxf_path):
        raise FileNotFoundError(dxf_path)

    doc = ezdxf.readfile(dxf_path)
    msp = doc.modelspace()

    estratos = {}      # nombre -> shapely Polygon
    contorno_polys = []
    terreno_line = None
    metadata = {"file": os.path.basename(dxf_path), "layers": []}

    # 1) Buscar HATCH (caso preferido: define la region rellena)
    for e in msp.query("HATCH"):
        layer = e.dxf.layer
        if not layer.upper().startswith("ESTRATO"):
            continue
        nombre = _normalize_horizon_name(layer)
        for path in e.paths:
            pts = _close(_pts_from_hatch_path(path))
            if len(pts) < 4:
                continue
            try:
                poly = Polygon(pts)
                if not poly.is_valid:
                    poly = poly.buffer(0)
                if poly.area > 0:
                    if nombre in estratos:
                        estratos[nombre] = unary_union([estratos[nombre], poly])
                    else:
                        estratos[nombre] = poly
            except Exception as ex:
                print(f"  [WARN] HATCH {layer}: {ex}")

    # 2) Si no hubo HATCH, usar LWPOLYLINE cerradas por layer ESTRATO_*
    if not estratos:
        for e in msp.query("LWPOLYLINE"):
            layer = e.dxf.layer
            if not layer.upper().startswith("ESTRATO"):
                continue
            if not e.closed:
                continue
            nombre = _normalize_horizon_name(layer)
            pts = _close(_pts_from_lwpolyline(e))
            poly = Polygon(pts)
            if not poly.is_valid:
                poly = poly.buffer(0)
            if poly.area > 0:
                estratos[nombre] = poly

    # 3) Bordes individuales en CONTORNO (informativo)
    for e in msp.query('LWPOLYLINE[layer=="CONTORNO"]'):
        pts = _pts_from_lwpolyline(e)
        if e.closed:
            contorno_polys.append(Polygon(_close(pts)))
        else:
            contorno_polys.append(LineString(pts))

    # 4) Terreno (linea de superficie)
    for e in msp.query('LWPOLYLINE[layer=="TERRENO"]'):
        terreno_line = LineString(_pts_from_lwpolyline(e))

    # 5) Bounding box global
    all_pts = []
    for p in estratos.values():
        all_pts.extend(list(p.exterior.coords))
    if not all_pts and contorno_polys:
        for c in contorno_polys:
            if hasattr(c, "exterior"):
                all_pts.extend(list(c.exterior.coords))
            else:
                all_pts.extend(list(c.coords))

    if all_pts:
        xs = [p[0] for p in all_pts]
        ys = [p[1] for p in all_pts]
        metadata["bbox"] = dict(xmin=min(xs), xmax=max(xs),
                                ymin=min(ys), ymax=max(ys),
                                Lx=max(xs) - min(xs),
                                Ly=max(ys) - min(ys))
    metadata["n_estratos"] = len(estratos)
    metadata["estratos"] = list(estratos.keys())

    return dict(estratos=estratos,
                contorno=contorno_polys,
                terreno=terreno_line,
                metadata=metadata)


# ----------------- CLI ----------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Inspecciona / convierte un DXF de talud multi-estrato")
    ap.add_argument("dxf", help="Path al archivo DXF")
    ap.add_argument("--out", help="JSON de salida (opcional)")
    ap.add_argument("--plot", help="PNG diagnostico (opcional)")
    args = ap.parse_args()

    data = parse_dxf(args.dxf)

    print(f"\n=== {data['metadata']['file']} ===")
    bbox = data["metadata"].get("bbox", {})
    if bbox:
        print(f"Bounding box: x ∈ [{bbox['xmin']:.2f}, {bbox['xmax']:.2f}]  ({bbox['Lx']:.2f} m)")
        print(f"              y ∈ [{bbox['ymin']:.2f}, {bbox['ymax']:.2f}]  ({bbox['Ly']:.2f} m)")
    print(f"\nEstratos encontrados: {data['metadata']['n_estratos']}")
    for nombre, poly in data["estratos"].items():
        area = poly.area
        cx, cy = poly.centroid.x, poly.centroid.y
        print(f"  [{nombre}]  area={area:.1f} m²  centroide=({cx:.1f}, {cy:.1f})")

    if data["terreno"] is not None:
        coords = list(data["terreno"].coords)
        print(f"\nTerreno: linea {len(coords)} puntos")
        ys = [c[1] for c in coords]
        print(f"  cota: min={min(ys):.2f}  max={max(ys):.2f}")

    if args.out:
        out = {
            "metadata": data["metadata"],
            "estratos": {n: list(p.exterior.coords) for n, p in data["estratos"].items()},
        }
        with open(args.out, "w") as f:
            json.dump(out, f, indent=2, default=str)
        print(f"\n[OK] {args.out}")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Polygon as MplPoly
        from matplotlib.collections import PatchCollection
        fig, ax = plt.subplots(figsize=(14, 6))
        cmap = plt.cm.tab10
        for i, (nombre, poly) in enumerate(data["estratos"].items()):
            xx, yy = poly.exterior.xy
            ax.fill(xx, yy, color=cmap(i % 10), alpha=0.55,
                    label=f"Estrato {nombre}", edgecolor="k", lw=0.8)
        if data["terreno"] is not None:
            tx, ty = data["terreno"].xy
            ax.plot(tx, ty, "k-", lw=1.5, label="Terreno")
        ax.set_aspect("equal")
        ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
        ax.legend(loc="upper right", fontsize=9)
        ax.set_title(f"DXF parse: {data['metadata']['file']}")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(args.plot, dpi=130)
        print(f"[OK] {args.plot}")


if __name__ == "__main__":
    main()
