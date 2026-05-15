"""Visualiza una malla multi-estrato exportada en .vtk."""
import argparse
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio

CMAP_ESTRATOS = ["#9bc4e2", "#f4b860", "#7fbf7f", "#e07a5f",
                 "#b97d76", "#7a6f9b", "#cfa9c9", "#8da5b5"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vtk")
    ap.add_argument("--out", default="fig_malla.png")
    args = ap.parse_args()

    m = meshio.read(args.vtk)
    pts = m.points[:, :2]
    tri = None
    cell_groups = None
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            tri = cb.data[:, :3]
            break

    # Buscar marker de grupo por elemento si existe
    group_id = None
    for k, v in m.cell_data.items():
        if "gmsh" in k.lower() or "group" in k.lower() or "physical" in k.lower():
            for arr in v:
                arr = np.array(arr).flatten()
                if len(arr) == len(tri):
                    group_id = arr
                    break
            if group_id is not None:
                break

    fig, ax = plt.subplots(figsize=(14, 5.5))
    ax.triplot(pts[:, 0], pts[:, 1], tri, color="k", lw=0.15, alpha=0.5)

    if group_id is not None:
        for gi in sorted(np.unique(group_id)):
            color = CMAP_ESTRATOS[(gi - 1) % len(CMAP_ESTRATOS)]
            mask = group_id == gi
            ax.tripcolor(pts[:, 0], pts[:, 1], tri[mask],
                         facecolors=np.full(mask.sum(), gi, dtype=float),
                         cmap=plt.cm.tab10, edgecolors="none", alpha=0.65,
                         vmin=0, vmax=10)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.set_title(f"Malla: {os.path.basename(args.vtk)}  ({len(pts)} nodos, {len(tri)} elementos)",
                 fontweight="bold")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
