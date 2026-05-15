"""Postproceso elástico: contornos de |u|, malla deformada y σyy."""
import argparse
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio
import gmsh


def read_med_via_meshio(med):
    m = meshio.read(med, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            tri = cb.data[:, :3]
            break
    fields = {k: np.array(v) for k, v in m.point_data.items()}
    return pts, tri, fields


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("med")
    ap.add_argument("--out", default="fig_elastico.png")
    args = ap.parse_args()

    pts, tri, fields = read_med_via_meshio(args.med)
    print("Campos:", list(fields.keys()))

    # Buscar DEPL
    disp = None
    for k, v in fields.items():
        if "DEPL" in k.upper():
            disp = v
            print(f"  DEPL: {k}, shape={v.shape}")
            break

    sigm = None
    for k, v in fields.items():
        if "SIGM" in k.upper():
            sigm = v
            print(f"  SIGM: {k}, shape={v.shape}")
            break

    ux, uy = disp[:, 0], disp[:, 1]
    umag = np.sqrt(ux**2 + uy**2)
    print(f"|u| max = {umag.max()*1000:.1f} mm")
    print(f"uy min  = {uy.min()*1000:.1f} mm  (asentamiento)")

    # Movimiento rigido (medio): restarlo para ver deformacion relativa
    # se calcula sobre los nodos de la base (cota minima)
    ymin = pts[:, 1].min()
    base_mask = pts[:, 1] < ymin + 0.5
    uy_base = uy[base_mask].mean() if base_mask.any() else uy.mean()
    ux_base = ux[base_mask].mean() if base_mask.any() else ux.mean()
    print(f"u_base   = ({ux_base*1000:.1f}, {uy_base*1000:.1f}) mm  (movimiento rigido)")

    ux_rel = ux - ux_base
    uy_rel = uy - uy_base
    umag_rel = np.sqrt(ux_rel**2 + uy_rel**2)
    print(f"|u_rel|max = {umag_rel.max()*1000:.1f} mm  (deformacion relativa)")

    # Layout 2x2
    fig, axes = plt.subplots(2, 2, figsize=(18, 10))

    # 1) |u|
    ax = axes[0, 0]
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, umag * 1000,
                      shading='gouraud', cmap='Blues')
    ax.triplot(pts[:, 0], pts[:, 1], tri, color='k', lw=0.1, alpha=0.25)
    plt.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
    ax.set_aspect('equal')
    ax.set_title(f"Magnitud de desplazamiento |u|\nmax = {umag.max()*1000:.1f} mm",
                 fontweight='bold')
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")

    # 2) uy (asentamiento vertical, negativo = baja)
    ax = axes[0, 1]
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, uy * 1000,
                      shading='gouraud', cmap='RdBu')
    ax.triplot(pts[:, 0], pts[:, 1], tri, color='k', lw=0.1, alpha=0.25)
    plt.colorbar(tc, ax=ax, shrink=0.85).set_label('uy [mm]')
    ax.set_aspect('equal')
    ax.set_title(f"Asentamiento vertical uy\nmin = {uy.min()*1000:.1f} mm",
                 fontweight='bold')
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")

    # 3) σyy (tensión vertical)
    if sigm is not None and sigm.ndim == 2 and sigm.shape[1] >= 2:
        syy = sigm[:, 1] / 1000.0   # Pa -> kPa
        ax = axes[1, 0]
        tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, syy,
                          shading='gouraud', cmap='RdYlBu_r')
        ax.triplot(pts[:, 0], pts[:, 1], tri, color='k', lw=0.1, alpha=0.25)
        plt.colorbar(tc, ax=ax, shrink=0.85).set_label('σyy [kPa]')
        ax.set_aspect('equal')
        ax.set_title(f"Tensión vertical σyy\nrange [{syy.min():.0f}, {syy.max():.0f}] kPa",
                     fontweight='bold')
        ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    else:
        axes[1, 0].text(0.5, 0.5, "Sin σyy", ha='center', transform=axes[1, 0].transAxes)
        axes[1, 0].set_axis_off()

    # 4) Malla deformada SIN amplificacion (la deformacion ya es enorme: ~2.8 m)
    ax = axes[1, 1]
    scale = 1.0   # SIN amplificacion
    pts_def = pts.copy()
    pts_def[:, 0] += scale * ux
    pts_def[:, 1] += scale * uy
    # Malla original en gris
    ax.triplot(pts[:, 0], pts[:, 1], tri, color='#bbbbbb', lw=0.35, alpha=0.7)
    # Malla deformada coloreada por magnitud
    tc = ax.tripcolor(pts_def[:, 0], pts_def[:, 1], tri, umag * 1000,
                      shading='gouraud', cmap='Reds')
    ax.triplot(pts_def[:, 0], pts_def[:, 1], tri, color='black',
               lw=0.25, alpha=0.6)
    plt.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
    ax.set_aspect('equal')
    bbox = (pts[:, 0].max() - pts[:, 0].min(),
            pts[:, 1].max() - pts[:, 1].min())
    margin_x = 0.05 * bbox[0]
    margin_y = 0.10 * bbox[1]
    # incluir tanto puntos originales como deformados
    xmin_all = min(pts[:, 0].min(), pts_def[:, 0].min()) - margin_x
    xmax_all = max(pts[:, 0].max(), pts_def[:, 0].max()) + margin_x
    ymin_all = min(pts[:, 1].min(), pts_def[:, 1].min()) - margin_y
    ymax_all = max(pts[:, 1].max(), pts_def[:, 1].max()) + margin_y
    ax.set_xlim(xmin_all, xmax_all)
    ax.set_ylim(ymin_all, ymax_all)
    ax.set_title(f"Malla deformada SIN amplificacion (×1)\n"
                 f"gris=original, color=deformada  --  |u|max={umag.max()*1000:.1f} mm "
                 f"= {umag.max():.2f} m",
                 fontweight='bold')
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")

    fig.suptitle("SUSANA - Análisis ELÁSTICO lineal bajo gravedad (Code Aster)\n"
                 "Malla 12.536 nodos / 23.771 elementos / 4 estratos Dearman",
                 fontsize=13, fontweight='bold')
    fig.tight_layout()
    fig.savefig(args.out, dpi=140, bbox_inches='tight')
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
