"""
Malla deformada visible mostrando SOLO el incremento por SRF
(deformacion total en F=FS menos deformacion por gravedad en F=0.5).
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio

MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_F050.rmed"
MED_FS  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_F146.rmed"
OUT     = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/fig_malla_srf_only.png"

def read_med(med):
    m = meshio.read(med, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle","triangle6"):
            tri = cb.data[:, :3]; break
    disp = None
    for k, v in m.point_data.items():
        if "DEPL" in k.upper():
            disp = np.array(v); break
    return pts, tri, disp

pts, tri, dR = read_med(MED_REF)
_,   _,   dF = read_med(MED_FS)

# Δu = SRF aislando gravedad
dux = dF[:, 0] - dR[:, 0]
duy = dF[:, 1] - dR[:, 1]
dum = np.sqrt(dux**2 + duy**2)
print(f"|Δu| max = {dum.max()*1000:.1f} mm")

# Contorno externo
def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0) + 1
    return [(a,b) for (a,b),c in edges.items() if c == 1]
ext = boundary(pts, tri)

# Escala automatica: target deformacion visible = 10% del ancho
bbox = (pts[:, 0].max() - pts[:, 0].min(),
        pts[:, 1].max() - pts[:, 1].min())
target = 0.10 * min(bbox)
scale = target / max(dum.max(), 1e-9)
print(f"Factor de amplificacion: ×{scale:.0f}")

# Malla deformada (puntos originales + Δu amplificada)
pts_def = pts.copy()
pts_def[:, 0] += scale * dux
pts_def[:, 1] += scale * duy

# Figura grande, una sola con la malla bien visible
fig, ax = plt.subplots(figsize=(18, 8))

# 1. Malla original en gris claro
ax.triplot(pts[:, 0], pts[:, 1], tri, color='#cccccc', lw=0.35, alpha=0.7,
           label='_orig')
# Contorno original
for a, b in ext:
    ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
            color='#777777', lw=1.2, alpha=0.6, ls='--')

# 2. Malla deformada coloreada por |Δu|
tc = ax.tripcolor(pts_def[:, 0], pts_def[:, 1], tri, dum * 1000,
                  shading='gouraud', cmap='Reds', alpha=0.9)
# Malla triangular VISIBLE sobre la deformada
ax.triplot(pts_def[:, 0], pts_def[:, 1], tri,
           color='black', lw=0.35, alpha=0.7)
# Contorno deformado
for a, b in ext:
    ax.plot([pts_def[a, 0], pts_def[b, 0]],
            [pts_def[a, 1], pts_def[b, 1]],
            color='#400000', lw=1.5)

cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
cbar.set_label('|Δu| = |u(F=FS) - u(F=0.5)|  [mm]', fontsize=12)

ax.set_aspect('equal')
ax.set_xlabel('x [m]', fontsize=12)
ax.set_ylabel('y [m]  (cota s.n.m.)', fontsize=12)
ax.set_title(
    f"Talud Susana - Malla deformada por SRF (×{scale:.0f})  --  "
    f"|Δu|max = {dum.max()*1000:.1f} mm  --  FS = 1.46\n"
    f"Gris: malla original  |  Negro: malla deformada (gravedad restada)",
    fontsize=12, fontweight='bold')

# Limites con margen
xmin, xmax = pts[:, 0].min(), pts[:, 0].max()
ymin, ymax = pts[:, 1].min(), pts[:, 1].max()
margin_x = 0.04 * (xmax - xmin)
margin_y = 0.10 * (ymax - ymin)
ax.set_xlim(xmin - margin_x, xmax + margin_x)
ax.set_ylim(ymin - margin_y, ymax + margin_y)
ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUT, dpi=170, bbox_inches='tight')
print(f"[OK] {OUT}")
