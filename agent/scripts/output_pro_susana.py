"""
Output PROFESIONAL Susana - 4 figuras x 3 paletas.

REGLA: Todo es Δ relativo a F=1.0 (gravedad restada).
       Estratos visibles via contornos.
       Línea original visible en malla deformada.
       Escala gráfica horizontal en metros.

Genera para cada paleta {GEO, PLAXIS, SLIDE2}:
  1) deplazamiento_<paleta>.png   - Δ|u|
  2) gamma_max_<paleta>.png       - Δγ_max (banda de cizalla)
  3) malla_deformada_<paleta>.png - malla deformada + linea original + escala
  4) curva_convergencia_<paleta>.png - F vs Δu_max
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, FancyBboxPatch, Rectangle
import meshio

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_dxf import parse_dxf

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
# Caso c=20 phi=22 en VI (parámetros debilitados)
MED_FS  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s4_dyna_relax.rmed"
CASO_TAG = "c=20 kPa, φ'=22°"
RESULTS_TXT = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/srf_results.txt"
DXF = "/Users/felipeuribe/Library/CloudStorage/OneDrive-UTechEngineerings.a.s/UTECH - PROYECTOS/U_260001-GEO-CEMX-MACEO-SUSANA/002-Memorias/seccion_A_susana.dxf"
FS_VAL = 1.46

# ============================================================
# 3 PALETAS PROFESIONALES
# ============================================================
PALETAS = {
    "GEO": {
        "label": "GEO (geotécnico clásico)",
        "displ":   "YlOrRd",   # blanco-amarillo-naranja-rojo (Plaxis-style)
        "gamma":   LinearSegmentedColormap.from_list("geo_gamma", [
            "#ffffff", "#fee8c8", "#fdbb84", "#e34a33",
            "#7b3294", "#1f1f1f"], N=256),
        "mesh":    "Reds",
    },
    "PLAXIS": {
        "label": "PLAXIS (RS2/Plaxis)",
        "displ": LinearSegmentedColormap.from_list("plaxis", [
            "#0a1f3d", "#0040ff", "#00aaff", "#00ffaa",
            "#80ff00", "#ffff00", "#ff8000", "#ff0000", "#800000"], N=512),
        "gamma": LinearSegmentedColormap.from_list("plaxis_gamma", [
            "#1a1aa0", "#0040ff", "#00aaff", "#00ffaa",
            "#80ff00", "#ffff00", "#ff8000", "#ff2000", "#800000"], N=512),
        "mesh":  LinearSegmentedColormap.from_list("plaxis_mesh", [
            "#f0f4ff", "#a0c0ff", "#4080ff", "#0040c0", "#001a80"], N=256),
    },
    "SLIDE2": {
        "label": "SLIDE2 (Rocscience)",
        "displ": "viridis",
        "gamma": LinearSegmentedColormap.from_list("slide2_gamma", [
            "#440154", "#3b528b", "#21918c", "#5ec962",
            "#fde725", "#ff7f00", "#dc143c"], N=512),
        "mesh":  "magma",
    },
}

ESTRATO_COLOR = {
    "I":   "#9bc4e2",
    "IV":  "#f4b860",
    "V":   "#7fbf7f",
    "VI":  "#e07a5f",
}


# ============================================================
# Helpers
# ============================================================
def read_med(path):
    m = meshio.read(path, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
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


def draw_estratos_overlay(ax, estratos_dict, alpha=0.0, line_color='#444444', lw=1.2):
    """Dibuja SOLO los contornos de cada estrato (sin relleno) sobre el campo."""
    for nombre, poly in estratos_dict.items():
        xs, ys = poly.exterior.xy
        ax.plot(xs, ys, color=line_color, lw=lw, alpha=0.7, zorder=5)


def draw_scale_bar(ax, x0, y0, length=20, label_above="m"):
    """Escala gráfica horizontal estilo plano arquitectónico."""
    # Barra blanca-negra alternada
    n_div = 4
    dx = length / n_div
    for i in range(n_div):
        color = 'black' if i % 2 == 0 else 'white'
        rect = Rectangle((x0 + i*dx, y0), dx, length*0.06,
                         facecolor=color, edgecolor='black', lw=0.8, zorder=10)
        ax.add_patch(rect)
    # Ticks
    for i in range(n_div + 1):
        ax.plot([x0 + i*dx, x0 + i*dx],
                [y0, y0 - length*0.04], color='black', lw=0.8, zorder=10)
        ax.text(x0 + i*dx, y0 - length*0.18,
                f"{int(i*dx)}", ha='center', fontsize=8, zorder=10)
    ax.text(x0 + length/2, y0 + length*0.16, f"Escala (m)",
            ha='center', fontsize=8, style='italic', zorder=10)


def draw_north_arrow(ax, x0, y0, size=5):
    """Flecha de norte simple."""
    ax.annotate("", xy=(x0, y0+size), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="->", color='black', lw=1.5),
                zorder=10)
    ax.text(x0, y0+size+0.5, "N", ha='center', fontsize=9,
            fontweight='bold', zorder=10)


# ============================================================
# Cargar datos
# ============================================================
print("Cargando MED y DXF...")
pts, tri, m_r = read_med(MED_REF)
dispR = get_last(m_r, "DEPL")
epsR  = get_last(m_r, "EPSI")

_, _, m_f = read_med(MED_FS)
dispF = get_last(m_f, "DEPL")
epsF  = get_last(m_f, "EPSI")

uxR, uyR = dispR[:,0], dispR[:,1]
uxF, uyF = dispF[:,0], dispF[:,1]
umR = np.sqrt(uxR**2 + uyR**2)
umF = np.sqrt(uxF**2 + uyF**2)
dux = uxF - uxR; duy = uyF - uyR
umD = np.sqrt(dux**2 + duy**2)

gR = gamma_max(epsR)
gF = gamma_max(epsF)
gD = np.maximum(gF - gR, 0.0)

ext = boundary(pts, tri)
poly_xy = domain_polygon(ext, pts)

# Estratos para overlay
dxf_data = parse_dxf(DXF)
estratos = dxf_data["estratos"]
terreno = dxf_data["terreno"]
tx, ty = terreno.xy

# Bounding box
xmin, xmax = pts[:,0].min(), pts[:,0].max()
ymin, ymax = pts[:,1].min(), pts[:,1].max()
mx = 0.04*(xmax-xmin)
my = 0.10*(ymax-ymin)


# ============================================================
# Generadores de cada figura para una paleta dada
# ============================================================
def setup_ax(ax, title, xlabel='x [m]', ylabel='y [m]  (cota s.n.m.)'):
    ax.set_aspect('equal')
    ax.set_xlim(xmin - mx, xmax + mx)
    ax.set_ylim(ymin - my, ymax + my)
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_title(title, fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2, linestyle=':')


def clip_to_domain(ax, tc):
    """Aplica clip al poligono del dominio."""
    if poly_xy is None: return
    patch = PathPatch(MplPath(poly_xy), transform=ax.transData,
                      fc='none', ec='none')
    ax.add_patch(patch)
    if hasattr(tc, 'collections'):
        for c in tc.collections:
            c.set_clip_path(patch)
    else:
        tc.set_clip_path(patch)


def fig_desplazamiento(paleta_name, paleta):
    """Fig 1: Δ|u| solo colores (sin isolineas)."""
    fig, ax = plt.subplots(figsize=(15, 6.5))
    vmax = np.percentile(umD*1000, 99) * 0.95
    levels = np.linspace(0, vmax, 80)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, umD*1000,
                        levels=levels, cmap=paleta["displ"], extend='max')
    clip_to_domain(ax, tc)
    # SIN isolineas - solo colores
    # Estratos: lineas tenues
    draw_estratos_overlay(ax, estratos)
    # Terreno original
    ax.plot(tx, ty, color='black', lw=1.6, zorder=6)
    # Colorbar
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δ|u| [mm]  (relativo a F=1.0)', fontsize=10)
    # Escala
    draw_scale_bar(ax, 5, 913, length=40)
    setup_ax(ax,
        f"Δ|u| - Desplazamiento por SRF (gravedad restada)  |  FS = {FS_VAL}\n"
        f"max = {umD.max()*1000:.1f} mm   --   Paleta: {paleta['label']}")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"out_displ_{paleta_name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


def fig_gamma_max(paleta_name, paleta):
    """Fig 2: Δγ_max banda de cizalla (sin isolineas)."""
    fig, ax = plt.subplots(figsize=(15, 6.5))
    vmax = np.percentile(gD*100, 99) * 0.90
    levels = np.linspace(0, vmax, 80)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, gD*100,
                        levels=levels, cmap=paleta["gamma"], extend='max')
    clip_to_domain(ax, tc)
    # SIN isolineas - solo colores
    draw_estratos_overlay(ax, estratos)
    ax.plot(tx, ty, color='black', lw=1.6, zorder=6)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δγ$_{max}$ [%]  (relativo a F=1.0)', fontsize=10)
    draw_scale_bar(ax, 5, 913, length=40)
    setup_ax(ax,
        f"Δγ$_{{max}}$ - Banda de cizalla por SRF (gravedad restada)  |  FS = {FS_VAL}\n"
        f"max = {gD.max()*100:.3f}%   --   Paleta: {paleta['label']}")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"out_gamma_{paleta_name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


def fig_malla_deformada(paleta_name, paleta):
    """Fig 3: malla deformada con terreno original."""
    fig, ax = plt.subplots(figsize=(16, 7))
    # Amplificacion automatica para que Δu sea ~7% del lado menor
    sc = 0.07 * min(xmax-xmin, ymax-ymin) / max(umD.max(), 1e-9)
    pts_def = pts.copy()
    pts_def[:,0] += sc * dux
    pts_def[:,1] += sc * duy

    # Malla original (gris claro)
    ax.triplot(pts[:,0], pts[:,1], tri, color='#cccccc', lw=0.25, alpha=0.6)
    # Estratos overlay sobre la original
    for nombre, poly in estratos.items():
        xs, ys = poly.exterior.xy
        color = ESTRATO_COLOR.get(nombre, '#888888')
        ax.fill(xs, ys, color=color, alpha=0.18, zorder=1, edgecolor='gray', lw=0.6)
    # Terreno original SIEMPRE visible (linea negra mas gruesa)
    ax.plot(tx, ty, color='black', lw=1.8, zorder=6, label='Terreno original')

    # Malla deformada coloreada por Δ|u|
    tc = ax.tripcolor(pts_def[:,0], pts_def[:,1], tri, umD*1000,
                      shading='gouraud', cmap=paleta["mesh"], alpha=0.95)
    ax.triplot(pts_def[:,0], pts_def[:,1], tri, color='black',
               lw=0.25, alpha=0.5)
    # Contorno deformado destacado
    for a, b in ext:
        ax.plot([pts_def[a,0], pts_def[b,0]],
                [pts_def[a,1], pts_def[b,1]],
                color='#400000', lw=1.4, zorder=7)

    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δ|u| [mm]', fontsize=10)

    # Escala
    draw_scale_bar(ax, 5, 913, length=40)

    # Leyenda de estratos
    from matplotlib.patches import Patch
    legend_handles = [Patch(facecolor=ESTRATO_COLOR.get(n, '#888'),
                            alpha=0.4, edgecolor='gray',
                            label=f"Estrato {n}")
                      for n in estratos.keys()]
    legend_handles.append(plt.Line2D([], [], color='black', lw=1.8,
                                      label='Terreno original'))
    ax.legend(handles=legend_handles, loc='upper right',
              fontsize=8, framealpha=0.9)

    # Anotacion de amplificacion
    ax.text(0.02, 0.97, f"Amplificación ×{sc:.0f}",
            transform=ax.transAxes, va='top', ha='left',
            fontsize=11, fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
                      edgecolor='black', alpha=0.9))

    setup_ax(ax,
        f"Malla deformada por SRF (gravedad restada)  |  FS = {FS_VAL}   "
        f"Δ|u|max = {umD.max()*1000:.1f} mm\n"
        f"Paleta: {paleta['label']}")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"out_mesh_{paleta_name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


def fig_curva_convergencia(paleta_name, paleta):
    """Fig 4: F vs u_max curva SRF."""
    rows = []
    with open(RESULTS_TXT) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"): continue
            parts = line.split()
            if len(parts) >= 3:
                try:
                    Fv = float(parts[0]); ok = int(parts[1]); uv = float(parts[2])
                    rows.append((Fv, ok, uv))
                except ValueError: pass

    F_arr = np.array([r[0] for r in rows])
    ok_arr = np.array([r[1] for r in rows])
    u_arr = np.array([r[2] for r in rows])
    mask = (ok_arr == 1) & (u_arr > 0)
    F_ok = F_arr[mask]
    u_ok = u_arr[mask] * 1000

    # Restar u en F=1.0 (interpolar en la curva)
    if 1.0 in F_ok:
        u1 = u_ok[F_ok == 1.0][0]
    elif F_ok[0] < 1.0 < F_ok[-1]:
        u1 = np.interp(1.0, F_ok, u_ok)
    else:
        u1 = u_ok[0]
    du_ok = u_ok - u1

    F_div = F_arr[ok_arr==0].min() if (ok_arr==0).any() else None
    FS = F_ok.max()

    # Color principal segun paleta
    if paleta_name == "GEO":
        c_main = '#7b3294'; c_div = '#e34a33'; c_fs = '#d4af37'
    elif paleta_name == "PLAXIS":
        c_main = '#0a1f3d'; c_div = '#c9302c'; c_fs = '#d4af37'
    else:  # SLIDE2
        c_main = '#3b528b'; c_div = '#dc143c'; c_fs = '#5ec962'

    fig, ax = plt.subplots(figsize=(11, 6.5))
    ax.plot(F_ok, du_ok, 'o-', color=c_main, lw=2.4, ms=9,
            label='Δu (relativo a F=1.0)')
    if F_div is not None:
        ax.axvline(F_div, color=c_div, ls='--', lw=2.2,
                   label=f'Divergencia F={F_div:.2f}')
    ax.axvline(FS, color=c_fs, ls=':', lw=2.8, label=f'FS = {FS:.3f}')
    ax.axhline(0, color='gray', lw=0.6, alpha=0.5)
    ax.set_xlabel('Factor de reducción F', fontsize=12)
    ax.set_ylabel('Δu_max  [mm]   (relativo a F=1.0)', fontsize=12)
    ax.set_title(f"Curva de convergencia SRF - Talud Susana\n"
                 f"Paleta: {paleta['label']}",
                 fontsize=12, fontweight='bold')
    ax.grid(alpha=0.35, linestyle=':')
    ax.legend(loc='upper left', fontsize=11, framealpha=0.95)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"out_curva_{paleta_name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


# ============================================================
# Generar las 12 figuras (3 paletas x 4 tipos)
# ============================================================
for name, p in PALETAS.items():
    print(f"\n=== Paleta {name} ===")
    fig_desplazamiento(name, p)
    fig_gamma_max(name, p)
    fig_malla_deformada(name, p)
    fig_curva_convergencia(name, p)

print("\n[DONE] 12 figuras generadas en", OUT_DIR)
