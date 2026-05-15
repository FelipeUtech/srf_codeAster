"""Visualiza malla multi-estrato leyendo grupos físicos vía gmsh."""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio
import gmsh

ESTRATO_COLORS = {
    "I":   "#9bc4e2",   # bedrock - azul
    "II":  "#7fa9c4",
    "III": "#5e8da6",
    "IV":  "#f4b860",   # roca alterada - naranja
    "V":   "#7fbf7f",   # roca completamente meteorizada - verde
    "VI":  "#e07a5f",   # suelo residual - rojo
}

def _physical_groups_via_gmsh(med_path):
    """Extrae mapeo physical_tag -> nombre desde .med via gmsh."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(med_path)
    name_by_tag = {}
    for dim, tag in gmsh.model.getPhysicalGroups():
        if dim == 2:
            name_by_tag[tag] = gmsh.model.getPhysicalName(dim, tag).strip()
    gmsh.finalize()
    return name_by_tag


def _gmsh_get_elements_by_group(med_path):
    """Para cada grupo fisico 2D, devuelve los nodos de cada triangulo."""
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(med_path)

    groups = {}  # name -> list of (n1,n2,n3) 1-based
    coords = {}  # node_id -> (x,y)

    # Obtener todos los nodos
    node_tags, node_xyz, _ = gmsh.model.mesh.getNodes()
    for nt, i in zip(node_tags, range(0, len(node_xyz), 3)):
        coords[int(nt)] = (node_xyz[i], node_xyz[i+1])

    for dim, tag in gmsh.model.getPhysicalGroups():
        if dim != 2:
            continue
        name = gmsh.model.getPhysicalName(dim, tag).strip()
        # entidades pertenecientes al grupo
        ents = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
        tris = []
        for ent in ents:
            etypes, etags, enodes = gmsh.model.mesh.getElements(dim, ent)
            for et, tags_arr, nodes_arr in zip(etypes, etags, enodes):
                if et != 2:  # triangle
                    continue
                arr = list(nodes_arr)
                for i in range(0, len(arr), 3):
                    tris.append((arr[i], arr[i+1], arr[i+2]))
        groups[name] = tris
    gmsh.finalize()
    return groups, coords


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("med", help="Archivo .med (preferido) o .vtk")
    ap.add_argument("--out", default="fig_malla.png")
    args = ap.parse_args()

    med_path = args.med
    if not med_path.endswith(".med"):
        # buscar el .med adjunto
        candidate = med_path.replace(".vtk", ".med")
        if os.path.exists(candidate):
            med_path = candidate

    groups, coords = _gmsh_get_elements_by_group(med_path)
    print(f"[INFO] Grupos: {list(groups.keys())}")
    for name, tris in groups.items():
        print(f"  {name}: {len(tris)} elementos")

    # Convertir coords a array y mapear node_id -> indice
    sorted_nodes = sorted(coords.keys())
    idx_of = {nid: i for i, nid in enumerate(sorted_nodes)}
    pts = np.array([coords[n] for n in sorted_nodes])

    fig, ax = plt.subplots(figsize=(16, 6.5))

    total_tri = 0
    for name, tris in groups.items():
        label = name.replace("SUELO_", "").strip().upper()
        color = ESTRATO_COLORS.get(label, "#cccccc")
        tri_idx = np.array([[idx_of[n] for n in t] for t in tris], dtype=int)
        ax.tripcolor(pts[:, 0], pts[:, 1], tri_idx,
                     facecolors=np.full(len(tri_idx), 1.0),
                     cmap=plt.matplotlib.colors.ListedColormap([color]),
                     edgecolors="none", alpha=0.85)
        # malla
        ax.triplot(pts[:, 0], pts[:, 1], tri_idx, color="black", lw=0.15, alpha=0.4)
        total_tri += len(tri_idx)

    # Leyenda
    from matplotlib.patches import Patch
    legend_handles = []
    for name in groups:
        label = name.replace("SUELO_", "").strip().upper()
        color = ESTRATO_COLORS.get(label, "#cccccc")
        legend_handles.append(Patch(facecolor=color, edgecolor="k",
                                    label=f"Estrato {label}"))
    ax.legend(handles=legend_handles, loc="upper right",
              fontsize=11, framealpha=0.95)

    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]  (cota s.n.m.)")
    ax.set_title(f"Malla multi-estrato: {os.path.basename(med_path)}  "
                 f"({len(pts)} nodos, {total_tri} elementos)",
                 fontweight="bold", fontsize=12)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print(f"[OK] {args.out}")


if __name__ == "__main__":
    main()
