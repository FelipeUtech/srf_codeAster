"""
Banda cortante γ_max ULTRA-SUAVIZADA con tricontourf de muchos niveles.

Pipeline:
  1. Code Aster integra MC en puntos de Gauss (1 por TRI3 plane-strain)
  2. CALC_CHAMP extrapola a nodos -> EPSI_NOEU (promedio nodal)
  3. Python calcula γ_max nodal
  4. tricontourf con 60+ niveles -> isolíneas/relleno muy suave
  5. Opcional: re-interpolación bicúbica en grilla regular

Genera comparativa: estatico S5 vs dinamico S4 con regla Δ respecto F=1.0.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
import meshio
from scipy.ndimage import gaussian_filter
from scipy.interpolate import LinearNDInterpolator

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
MED_S5  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s5_indl.rmed"
MED_S4  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s4_dyna_relax.rmed"

cm_rs2 = LinearSegmentedColormap.from_list('rs2', [
    (0.00, '#1a1aa0'), (0.08, '#0040ff'), (0.20, '#00aaff'),
    (0.35, '#00ffaa'), (0.50, '#80ff00'), (0.65, '#ffff00'),
    (0.78, '#ff8000'), (0.90, '#ff2000'), (1.00, '#800000')
], N=512)   # 512 colores intermedios para máxima suavidad


def read_med(path):
    m = meshio.read(path, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle","triangle6"):
            tri = cb.data[:, :3]; break
    return pts, tri, m


def get_last(m, sub):
    keys = [k for k in m.point_data.keys() if sub in k.upper()]
    if not keys: return None
    def tof(k):
        if " - " in k:
            try: return float(k.split(" - ")[1])
            except: return -1
        return -1
    last = sorted(keys, key=tof)[-1]
    v = np.array(m.point_data[last])
    if v.ndim == 3: v = v[:, :, -1]
    return v


def gamma_max(eps):
    exx = eps[:,0]; eyy = eps[:,1]; exy = eps[:,3]
    return 2.0*np.sqrt(((exx-eyy)/2)**2 + exy**2)


def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0)+1
    return [(a,b) for (a,b),c in edges.items() if c==1]


def domain_polygon(ext, pts):
    adj = {}
    for a, b in ext:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    if not adj: return None
    start = next(iter(adj))
    poly = [start]; prev = None; cur = start
    while True:
        nx = [n for n in adj[cur] if n != prev]
        if not nx: break
        nxt = nx[0]
        if nxt == start: break
        poly.append(nxt); prev = cur; cur = nxt
        if len(poly) > len(adj) + 5: break
    return pts[poly]


# Cargar
print("Cargando MEDs...")
pts, tri, m_r = read_med(MED_REF)
epsR = get_last(m_r, "EPSI"); gR = gamma_max(epsR)

_, _, m_s5 = read_med(MED_S5)
eps_s5 = get_last(m_s5, "EPSI"); g_s5 = gamma_max(eps_s5)
dg_s5 = np.maximum(g_s5 - gR, 0.0)

_, _, m_s4 = read_med(MED_S4)
eps_s4 = get_last(m_s4, "EPSI"); g_s4 = gamma_max(eps_s4)
dg_s4 = np.maximum(g_s4 - gR, 0.0)

print(f"γ F=1.0   max = {gR.max()*100:.3f}%")
print(f"Δγ S5     max = {dg_s5.max()*100:.3f}%")
print(f"Δγ S4 DYN max = {dg_s4.max()*100:.3f}%")

ext = boundary(pts, tri)
poly_xy = domain_polygon(ext, pts)


def plot_smooth(ax, field, title, vmax=None, levels=60):
    """tricontourf con muchos niveles + clip al polígono."""
    if vmax is None:
        vmax = np.percentile(field, 99) * 0.85
    levels_array = np.linspace(0, vmax, levels)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, field,
                        levels=levels_array, cmap=cm_rs2, extend='max')
    # Contornos finos para profundidad visual
    ax.tricontour(pts[:,0], pts[:,1], tri, field,
                  levels=np.linspace(vmax*0.3, vmax, 8),
                  colors='#400000', linewidths=0.35, alpha=0.4)
    # Silueta del dominio
    if poly_xy is not None:
        ax.plot(np.append(poly_xy[:,0], poly_xy[0,0]),
                np.append(poly_xy[:,1], poly_xy[0,1]),
                color='#702070', lw=1.8)
        patch = PathPatch(MplPath(poly_xy), transform=ax.transData,
                          fc='none', ec='none')
        ax.add_patch(patch)
        for c in tc.collections:
            c.set_clip_path(patch)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δγ$_{max}$ [%]', fontsize=11)
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]')
    ax.set_ylabel('y [m]  (cota s.n.m.)')
    ax.set_title(title, fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)


# Comparativa S5 vs S4
fig, axes = plt.subplots(2, 1, figsize=(16, 11))

# Escala común para comparar
vmax_global = max(dg_s5.max(), dg_s4.max()) * 100 * 0.85

plot_smooth(axes[0], dg_s5*100,
            f"S5 ESTATICO baseline   --   Δγ$_{{max}}$ = γ(F=FS=1.46) − γ(F=1.0)\n"
            f"max = {dg_s5.max()*100:.2f}%   (tripcolor gouraud sobre EPSI_NOEU)",
            vmax=vmax_global, levels=80)

plot_smooth(axes[1], dg_s4*100,
            f"S4 DYNA_NON_LINE (dinamica + damping)   --   Δγ$_{{max}}$ = γ(F=FS) − γ(F=1.0)\n"
            f"max = {dg_s4.max()*100:.2f}%   (escala comparable con S5)",
            vmax=vmax_global, levels=80)

fig.suptitle("Talud Susana - Banda de cizalla Δγ_max SUAVIZADA (gouraud + tricontourf 80 niveles)\n"
             "Ambas con escala comun para comparacion directa",
             fontsize=13, fontweight='bold', y=0.995)
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_gamma_smooth_compare.png")
fig.savefig(out, dpi=160, bbox_inches='tight')
print(f"\n[OK] {out}")
