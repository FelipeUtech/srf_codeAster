"""
Banda cortante - Deformacion cortante maxima gamma_max.

Calcula gamma_max = 2*sqrt(((eps_xx - eps_yy)/2)^2 + eps_xy^2)
sobre el campo EPSI_NOEU TOTAL del estado en F=FS.

Convencion ingenieril: gamma_max es la maxima distorsion angular,
indicador clasico de banda de cizalla (RS2, Plaxis, Slide2).

Genera 2 versiones:
  - gamma_max TOTAL (incluye gravedad)
  - Delta_gamma_max RELATIVO a F=1.0 (banda aislada por SRF)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath
import meshio

MED_FS  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s5_indl.rmed"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
OUT     = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/fig_banda_cortante_final.png"

def read_med(path):
    m = meshio.read(path, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle","triangle6"):
            tri = cb.data[:, :3]; break
    return pts, tri, m

# Cargar estado FS
pts, tri, m_fs = read_med(MED_FS)

# Extraer EPSI_NOEU del paso final
def get_eps_last(m):
    keys = [k for k in m.point_data.keys() if "EPSI" in k.upper()]
    if not keys: return None
    def tof(k):
        if " - " in k:
            try: return float(k.split(" - ")[1])
            except: return -1
        return -1
    last = sorted(keys, key=tof)[-1]
    return np.array(m.point_data[last])

eps_fs = get_eps_last(m_fs)
print(f"EPSI FS shape: {eps_fs.shape}")

def gamma_max(eps):
    """Deformacion cortante maxima = 2*sqrt(((exx-eyy)/2)^2 + exy^2)"""
    exx = eps[:, 0]; eyy = eps[:, 1]; exy = eps[:, 3]
    return 2.0 * np.sqrt(((exx - eyy) / 2) ** 2 + exy ** 2)

g_total = gamma_max(eps_fs)

# Referencia F=1.0 para Delta gamma
g_ref = None
try:
    _, _, m_ref = read_med(MED_REF)
    eps_ref = get_eps_last(m_ref)
    if eps_ref is not None and eps_ref.shape == eps_fs.shape:
        g_ref = gamma_max(eps_ref)
        print(f"gamma F=1.0 max: {g_ref.max()*100:.3f}%")
except Exception as e:
    print(f"[WARN] No ref: {e}")

print(f"gamma TOTAL max: {g_total.max()*100:.3f}%")
if g_ref is not None:
    g_delta = np.maximum(g_total - g_ref, 0.0)
    print(f"Delta_gamma max: {g_delta.max()*100:.3f}%")

# Contorno externo
def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0)+1
    return [(a,b) for (a,b),c in edges.items() if c==1]
ext = boundary(pts, tri)

# Poligono del dominio (para clip)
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

poly_xy = domain_polygon(ext, pts)

# Paleta RS2/Plaxis: azul-cyan-verde-amarillo-rojo
cm_rs2 = LinearSegmentedColormap.from_list('rs2', [
    (0.00, '#1a1aa0'), (0.10, '#0040ff'), (0.25, '#00aaff'),
    (0.40, '#00ffaa'), (0.55, '#80ff00'), (0.70, '#ffff00'),
    (0.82, '#ff8000'), (0.92, '#ff2000'), (1.00, '#800000')
], N=256)


# ============================================================
# Figura - 2 paneles: gamma TOTAL  +  Delta_gamma (banda aislada)
# ============================================================
fig, axes = plt.subplots(2, 1, figsize=(16, 11))

# Panel 1: gamma_max TOTAL
ax = axes[0]
vmax_t = np.percentile(g_total, 99) * 0.7
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, g_total*100,
                  shading='gouraud', cmap=cm_rs2,
                  vmin=0, vmax=vmax_t*100)
# isolineas para destacar la banda
ax.tricontour(pts[:,0], pts[:,1], tri, g_total*100,
              levels=np.linspace(vmax_t*30, vmax_t*100, 5),
              colors='#400000', linewidths=0.5, alpha=0.6)
# silueta del talud
if poly_xy is not None:
    ax.plot(np.append(poly_xy[:,0], poly_xy[0,0]),
            np.append(poly_xy[:,1], poly_xy[0,1]),
            color='#702070', lw=2.0)
    patch = PathPatch(MplPath(poly_xy), transform=ax.transData,
                      fc='none', ec='none')
    ax.add_patch(patch)
    tc.set_clip_path(patch)
cbar = plt.colorbar(tc, ax=ax, shrink=0.9, pad=0.02)
cbar.set_label('γ$_{max}$ [%]', fontsize=11)
ax.set_aspect('equal')
ax.set_xlabel('x [m]')
ax.set_ylabel('y [m]  (cota s.n.m.)')
ax.set_title(f"Deformación cortante máxima TOTAL en F = FS = 1.46\n"
             f"γ$_{{max}}$ = 2·√(((ε$_{{xx}}$-ε$_{{yy}}$)/2)² + ε$_{{xy}}$²)   "
             f"|   max = {g_total.max()*100:.2f}%",
             fontsize=11, fontweight='bold')
ax.grid(alpha=0.25)

# Panel 2: Delta_gamma (relativo F=1.0)
if g_ref is not None:
    ax = axes[1]
    vmax_d = max(np.percentile(g_delta, 99) * 0.7, 1e-5)
    tc = ax.tripcolor(pts[:,0], pts[:,1], tri, g_delta*100,
                      shading='gouraud', cmap=cm_rs2,
                      vmin=0, vmax=vmax_d*100)
    ax.tricontour(pts[:,0], pts[:,1], tri, g_delta*100,
                  levels=np.linspace(vmax_d*30, vmax_d*100, 5),
                  colors='#400000', linewidths=0.5, alpha=0.6)
    if poly_xy is not None:
        ax.plot(np.append(poly_xy[:,0], poly_xy[0,0]),
                np.append(poly_xy[:,1], poly_xy[0,1]),
                color='#702070', lw=2.0)
        patch2 = PathPatch(MplPath(poly_xy), transform=ax.transData,
                           fc='none', ec='none')
        ax.add_patch(patch2)
        tc.set_clip_path(patch2)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.9, pad=0.02)
    cbar.set_label('Δγ$_{max}$ [%]', fontsize=11)
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]')
    ax.set_ylabel('y [m]  (cota s.n.m.)')
    ax.set_title(f"Δγ$_{{max}}$ = γ(F=FS) - γ(F=1.0)   "
                 f"BANDA DE CIZALLA AISLADA  (gravedad restada)\n"
                 f"max = {g_delta.max()*100:.2f}%",
                 fontsize=11, fontweight='bold')
    ax.grid(alpha=0.25)

fig.suptitle("Talud Susana CEMEX - Banda de cizalla por SRF Code Aster (FS=1.46, MC asociado)",
             fontsize=13, fontweight='bold', y=0.995)
fig.tight_layout()
fig.savefig(OUT, dpi=150, bbox_inches='tight')
print(f"\n[OK] {OUT}")
