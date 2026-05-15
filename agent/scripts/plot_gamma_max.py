"""
Deformacion angular maxima (gamma_max) por cada estrategia.

gamma_max = 2*sqrt(((exx - eyy)/2)^2 + exy^2)

Calcula gamma_max relativo a F=1.0 (gravedad restada) para aislar la banda de cizalla
inducida por el SRF, igual que hicimos con Δu.

Dashboard:
  - Panel por cada estrategia con paleta RS2 (azul-cyan-verde-amarillo-rojo)
  - Barra comparativa de gamma_max relativo
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import meshio

DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
REF_MED = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"

STRATEGIES = [
    ("s1_rech_lineaire", "S1 - RECH_LINEAIRE\n(linea de busqueda Newton)"),
    ("s2_pilotage",      "S2 - PILOTAGE\n(control desplazamiento)"),
    ("s3_grot_gdep",     "S3 - PETIT_REAC\n(geometria actualizada)"),
    ("s4_dyna_relax",    "S4 - DYNA_NON_LINE\n(dinamica + damping Rayleigh)"),
    ("s5_baseline_long", "S5 - BASELINE estatico\n(sub-particion agresiva)"),
]


def read_med(path):
    if not os.path.exists(path):
        return None
    try:
        return meshio.read(path, file_format="med")
    except Exception:
        return None


def get_eps_last(m):
    """Ultimo paso de EPSI_NOEU. Soporta claves multi-instant 'resu____EPSI_NOEU[i] - t'."""
    keys = [k for k in m.point_data.keys() if "EPSI" in k.upper()]
    if not keys:
        return None
    def t_of(k):
        if " - " in k:
            try: return float(k.split(" - ")[1])
            except: return -1
        return -1
    last = sorted(keys, key=t_of)[-1]
    v = np.array(m.point_data[last])
    if v.ndim == 3:
        v = v[:, :, -1]
    return v


def gamma_max(eps):
    """gamma_max = 2*sqrt(((exx-eyy)/2)^2 + exy^2). eps: (N, 4 o 6)."""
    exx = eps[:, 0]; eyy = eps[:, 1]; exy = eps[:, 3]
    return 2.0 * np.sqrt(((exx - eyy) / 2) ** 2 + exy ** 2)


def get_tri(m):
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            return cb.data[:, :3]
    return None


def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i + 1) % 3]))
            edges[(a, b)] = edges.get((a, b), 0) + 1
    return [(a, b) for (a, b), c in edges.items() if c == 1]


# ---- Referencia F=1.0 ----
m_ref = read_med(REF_MED)
eps_ref = None
if m_ref is not None:
    eps_ref = get_eps_last(m_ref)
    if eps_ref is not None:
        g_ref = gamma_max(eps_ref)
        print(f"[REF] gamma_max F=1.0 max = {g_ref.max():.4f}  ({g_ref.max()*100:.2f}%)")
else:
    g_ref = None

# ---- Cargar las 5 estrategias ----
results = {}
for key, title in STRATEGIES:
    med = os.path.join(DIR, f"{key}.rmed")
    m = read_med(med)
    if m is None:
        results[key] = None
        print(f"  [-] {key}: SIN .rmed")
        continue
    eps = get_eps_last(m)
    tri = get_tri(m)
    pts = m.points[:, :2]
    if eps is None or tri is None:
        results[key] = None
        continue
    g_total = gamma_max(eps)
    if eps_ref is not None and eps_ref.shape == eps.shape:
        g_rel = g_total - g_ref
        # Negativos por ruido numerico se ponen a 0
        g_rel = np.where(g_rel > 0, g_rel, 0.0)
    else:
        g_rel = g_total
    results[key] = dict(pts=pts, tri=tri,
                        g_total=g_total, g_rel=g_rel,
                        g_max_rel=g_rel.max(),
                        title=title, ext=boundary(pts, tri))
    print(f"  [+] {key}: gamma_max TOTAL={g_total.max()*100:.3f}%  "
          f"Δgamma_max={g_rel.max()*100:.3f}%")


# ============================================================
# Dashboard 3x2 + barra comparativa
# ============================================================
cm_rs2 = LinearSegmentedColormap.from_list('rs2', [
    (0.00, '#1a1aa0'), (0.10, '#0040ff'), (0.25, '#00aaff'),
    (0.40, '#00ffaa'), (0.55, '#80ff00'), (0.70, '#ffff00'),
    (0.82, '#ff8000'), (0.92, '#ff2000'), (1.00, '#800000')
], N=256)

fig = plt.figure(figsize=(20, 13))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.8], hspace=0.35, wspace=0.15)
axes_s = [fig.add_subplot(gs[i // 2, i % 2]) for i in range(5)]
ax_bar = fig.add_subplot(gs[2, :])

# Escala unica para que sean comparables: max global x 0.7 (clip para destacar bandas)
g_max_global = max((r['g_max_rel'] for r in results.values() if r is not None), default=0.01)
vmax = g_max_global * 0.7

for ax, (key, _) in zip(axes_s, STRATEGIES):
    r = results[key]
    if r is None:
        ax.text(0.5, 0.5, f"{key}\nNO CONVERGIO",
                ha='center', va='center', fontsize=14, color='red',
                transform=ax.transAxes)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor('red'); sp.set_lw(2)
        continue
    pts = r['pts']; tri = r['tri']; g = r['g_rel']
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, g,
                      shading='gouraud', cmap=cm_rs2, vmin=0, vmax=vmax)
    for a, b in r['ext']:
        ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
                color='black', lw=0.7, alpha=0.6)
    plt.colorbar(tc, ax=ax, shrink=0.75).set_label('Δγ_max [-]')
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]', fontsize=9); ax.set_ylabel('y [m]', fontsize=9)
    ax.set_title(f"{r['title']}\n"
                 f"Δγ_max = {r['g_max_rel']:.4f} = {r['g_max_rel']*100:.2f}%",
                 fontsize=10, fontweight='bold')

# Barra comparativa
labels = []; vals = []; colors = []
for key, _ in STRATEGIES:
    r = results[key]
    short = key.replace('_', ' ').upper()
    labels.append(short)
    if r is None:
        vals.append(0); colors.append('#aaaaaa')
    else:
        vals.append(r['g_max_rel'] * 100)   # como porcentaje
        colors.append('#0a1f3d')

bars = ax_bar.bar(labels, vals, color=colors, alpha=0.85, edgecolor='black', lw=0.8)
ax_bar.set_ylabel('Δγ_max [%]  (relativo F=1.0)', fontsize=11)
ax_bar.set_title('Δγ_max por SRF aislando gravedad - identifica banda de cizalla real',
                 fontsize=12, fontweight='bold')
ax_bar.grid(alpha=0.3, axis='y')
for bar, v in zip(bars, vals):
    if v > 0:
        ax_bar.text(bar.get_x() + bar.get_width()/2, v + max(vals)*0.02,
                    f'{v:.2f}%', ha='center', fontsize=11, fontweight='bold')
    else:
        ax_bar.text(bar.get_x() + bar.get_width()/2, max(vals)*0.03,
                    'FAIL', ha='center', fontsize=11, fontweight='bold', color='red')

fig.suptitle("Talud Susana - Δγ_max (deformacion cortante maxima) RELATIVA a F=1.0  -  Comparativa 5 estrategias",
             fontsize=13, fontweight='bold')

out = os.path.join(DIR, "fig_comparativa_gamma_max.png")
fig.savefig(out, dpi=130, bbox_inches='tight')
print(f"\n[OK] {out}")
