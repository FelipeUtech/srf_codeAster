"""Genera 3 figuras separadas grandes: |u|, sigma_yy, malla deformada."""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio

MED = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run"

# ----- leer MED -----
m = meshio.read(MED, file_format="med")
pts = m.points[:, :2]
tri = None
for cb in m.cells:
    if cb.type in ("triangle", "triangle6"):
        tri = cb.data[:, :3]; break

disp = None; sigm = None
for k, v in m.point_data.items():
    if "DEPL" in k.upper():
        disp = np.array(v)
    elif "SIGM" in k.upper():
        sigm = np.array(v)

ux, uy = disp[:, 0], disp[:, 1]
umag = np.sqrt(ux**2 + uy**2)
syy = sigm[:, 1] / 1000.0   # Pa -> kPa

print(f"|u| max  = {umag.max()*1000:.1f} mm")
print(f"uy min   = {uy.min()*1000:.1f} mm")
print(f"syy range = [{syy.min():.0f}, {syy.max():.0f}] kPa")

# silueta del talud (contorno externo del dominio)
def domain_boundary(pts, tri):
    """Bordes que aparecen en un solo triangulo = contorno externo."""
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a, b)] = edges.get((a, b), 0) + 1
    return [(a, b) for (a, b), c in edges.items() if c == 1]

ext_edges = domain_boundary(pts, tri)
print(f"Bordes externos: {len(ext_edges)} segmentos")


# =============================================================================
# FIG 1: Magnitud de desplazamiento |u|
# =============================================================================
fig, ax = plt.subplots(figsize=(16, 6.5))
tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, umag * 1000,
                  shading='gouraud', cmap='turbo')
# Contorno externo
for a, b in ext_edges:
    ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
            color='black', lw=0.6, alpha=0.6)
cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
cbar.set_label('|u| [mm]', fontsize=12)
ax.set_aspect('equal')
ax.set_xlabel('x [m]', fontsize=11)
ax.set_ylabel('y [m]  (cota s.n.m.)', fontsize=11)
ax.set_title(f"SUSANA - Magnitud de desplazamiento  |u|  bajo gravedad (elástico)\n"
             f"max = {umag.max()*1000:.1f} mm = {umag.max():.3f} m  |  "
             f"malla 12.536 nodos, 23.771 elementos",
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.25)
fig.tight_layout()
out1 = os.path.join(OUT_DIR, "fig_umag.png")
fig.savefig(out1, dpi=140, bbox_inches='tight')
print(f"[OK] {out1}")


# =============================================================================
# FIG 2: σyy (tensión vertical)
# =============================================================================
fig, ax = plt.subplots(figsize=(16, 6.5))
# Clipear extremos para que la escala destaque la mayoría
vmin = np.percentile(syy, 1)
vmax = np.percentile(syy, 99)
tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, syy,
                  shading='gouraud', cmap='RdYlBu_r', vmin=vmin, vmax=vmax)
for a, b in ext_edges:
    ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
            color='black', lw=0.6, alpha=0.6)
cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
cbar.set_label('σ$_{yy}$ [kPa]  (negativo = compresión)', fontsize=12)
ax.set_aspect('equal')
ax.set_xlabel('x [m]', fontsize=11)
ax.set_ylabel('y [m]  (cota s.n.m.)', fontsize=11)
ax.set_title(f"SUSANA - Tensión vertical  σ$_{{yy}}$  bajo gravedad\n"
             f"rango total = [{syy.min():.0f}, {syy.max():.0f}] kPa  |  "
             f"compresión máxima en bedrock",
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.25)
fig.tight_layout()
out2 = os.path.join(OUT_DIR, "fig_sigma_yy.png")
fig.savefig(out2, dpi=140, bbox_inches='tight')
print(f"[OK] {out2}")


# =============================================================================
# FIG 3: Malla deformada x1 + comparación con original
# =============================================================================
fig, axes = plt.subplots(1, 2, figsize=(20, 7))

# Panel izquierdo: malla original con flechas de u
ax = axes[0]
ax.triplot(pts[:, 0], pts[:, 1], tri, color='#bbbbbb', lw=0.25, alpha=0.7)
# contorno
for a, b in ext_edges:
    ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
            color='black', lw=1.0)
# fondo coloreado
tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, umag * 1000,
                  shading='gouraud', cmap='turbo', alpha=0.55)
# Subsamplear y dibujar flechas
from scipy.interpolate import LinearNDInterpolator
fx = LinearNDInterpolator(pts, ux, fill_value=0.0)
fy = LinearNDInterpolator(pts, uy, fill_value=0.0)
nx, ny = 30, 12
xs = np.linspace(2, 159, nx)
ys = np.linspace(913, 972, ny)
XX, YY = np.meshgrid(xs, ys)
UX = fx(XX, YY); UY = fy(XX, YY)
UM = np.sqrt(UX**2 + UY**2)
# mascara: filtrar puntos fuera por mat path del contorno
from matplotlib.path import Path as MplPath
# construir un poligono cerrado de los bordes externos
def assemble_polygon(edges, pts):
    """Encadenar segmentos en un poligono cerrado."""
    # adjacency
    adj = {}
    for a, b in edges:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    if not adj:
        return []
    start = next(iter(adj))
    poly = [start]
    prev = None
    cur = start
    while True:
        nexts = [n for n in adj[cur] if n != prev]
        if not nexts:
            break
        nxt = nexts[0]
        if nxt == start:
            break
        poly.append(nxt)
        prev = cur
        cur = nxt
        if len(poly) > len(adj) + 5:
            break
    return poly

poly_idx = assemble_polygon(ext_edges, pts)
if poly_idx:
    poly_xy = pts[poly_idx]
    path = MplPath(poly_xy)
    inside = path.contains_points(np.column_stack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
else:
    inside = np.ones_like(XX, dtype=bool)
UX = np.where(inside, UX, np.nan)
UY = np.where(inside, UY, np.nan)
UM_show = np.where(inside, UM*1000, np.nan)
q = ax.quiver(XX, YY, UX, UY, UM_show,
              cmap='Reds', scale=15, width=0.0025,
              headwidth=3.5, headlength=4, edgecolor='k', linewidth=0.2)
plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title("Configuración original + vectores u\n"
             "(longitudes proporcionales a |u|)",
             fontweight='bold', fontsize=11)
ax.set_xlim(-5, 167); ax.set_ylim(906, 980)
ax.grid(alpha=0.2)

# Panel derecho: malla deformada x1 sobre la original
ax = axes[1]
pts_def = pts.copy()
pts_def[:, 0] += ux
pts_def[:, 1] += uy
# original (gris claro)
ax.triplot(pts[:, 0], pts[:, 1], tri, color='#cccccc', lw=0.25, alpha=0.6)
for a, b in ext_edges:
    ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
            color='#777777', lw=1.0, alpha=0.7, ls='--', label='_orig')
# deformada
tc2 = ax.tripcolor(pts_def[:, 0], pts_def[:, 1], tri, umag * 1000,
                   shading='gouraud', cmap='Reds')
ax.triplot(pts_def[:, 0], pts_def[:, 1], tri, color='black', lw=0.25, alpha=0.6)
for a, b in ext_edges:
    ax.plot([pts_def[a, 0], pts_def[b, 0]],
            [pts_def[a, 1], pts_def[b, 1]],
            color='#400000', lw=1.2)
plt.colorbar(tc2, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"Malla deformada SIN amplificar (×1)\n"
             f"gris = original, color = deformada  -  asentamiento real {umag.max():.2f} m",
             fontweight='bold', fontsize=11)
ax.set_xlim(-5, 167)
ax.set_ylim(min(908, pts_def[:, 1].min() - 3), 980)
ax.grid(alpha=0.2)

fig.suptitle(f"SUSANA - Análisis elástico bajo gravedad — Asentamiento total {umag.max():.2f} m",
             fontsize=13, fontweight='bold', y=0.995)
fig.tight_layout()
out3 = os.path.join(OUT_DIR, "fig_deformada_x1.png")
fig.savefig(out3, dpi=140, bbox_inches='tight')
print(f"[OK] {out3}")
