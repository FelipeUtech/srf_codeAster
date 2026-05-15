"""
Output PROFESIONAL Susana - 3 PALETAS NUEVAS (Sismico/Editorial/Minero).

Mantiene la regla:
  - Todo Δ relativo a F=1.0
  - Estratos visibles
  - Línea original en malla deformada
  - Escala gráfica visible
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Rectangle, Patch
import meshio

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_dxf import parse_dxf

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
MED_FS  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s4_dyna_relax.rmed"
RESULTS_TXT = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/srf_results.txt"
DXF = "/Users/felipeuribe/Library/CloudStorage/OneDrive-UTechEngineerings.a.s/UTECH - PROYECTOS/U_260001-GEO-CEMX-MACEO-SUSANA/002-Memorias/seccion_A_susana.dxf"
FS_VAL = 1.46

# ============================================================
# 3 PALETAS NUEVAS - distintas a GEO/PLAXIS/SLIDE2
# ============================================================
PALETAS = {
    "SISMICO": {
        "label": "SÍSMICO (USGS / shake-map)",
        "displ": LinearSegmentedColormap.from_list("sismico_d", [
            "#f5f5f5", "#fffacd", "#ffd700", "#ff8c00",
            "#dc143c", "#8b0000", "#4b0082"], N=512),
        "gamma": LinearSegmentedColormap.from_list("sismico_g", [
            "#e8e8e8", "#fff8dc", "#ffd700", "#ff6347",
            "#b22222", "#4b0082", "#1a0033"], N=512),
        "mesh": LinearSegmentedColormap.from_list("sismico_m", [
            "#fafafa", "#ffe4b5", "#ff8c00", "#cd5c5c", "#4b0082"], N=256),
        "c_main": '#dc143c', "c_div": '#4b0082', "c_fs": '#ff8c00',
        "bg": '#f0f0f0',
    },
    "EDITORIAL": {
        "label": "EDITORIAL (monocromático sobrio)",
        "displ": LinearSegmentedColormap.from_list("editorial_d", [
            "#ffffff", "#e8e1d4", "#c9b78a", "#9a7d3e",
            "#5e4b1f", "#2c2210"], N=512),
        "gamma": LinearSegmentedColormap.from_list("editorial_g", [
            "#fffef9", "#e6dcc5", "#b8a572", "#8b6e2c",
            "#5e4b1f", "#1a1408"], N=512),
        "mesh": LinearSegmentedColormap.from_list("editorial_m", [
            "#ffffff", "#dcd4c1", "#a89368", "#6e5530", "#1f1610"], N=256),
        "c_main": '#1f3a5f', "c_div": '#8b1a1a', "c_fs": '#8b6e2c',
        "bg": '#fbf9f4',
    },
    "MINERO": {
        "label": "MINERO (cobre / exploración geológica)",
        "displ": LinearSegmentedColormap.from_list("minero_d", [
            "#0d1b2a", "#1b4965", "#5a8f7b", "#cae9a3",
            "#f0d96a", "#d97706", "#a13a0a"], N=512),
        "gamma": LinearSegmentedColormap.from_list("minero_g", [
            "#0d1b2a", "#1b4965", "#5fa8d3", "#9bc995",
            "#f4d35e", "#ee964b", "#c9381a", "#5c0e0a"], N=512),
        "mesh": LinearSegmentedColormap.from_list("minero_m", [
            "#fef9e7", "#fde3a7", "#e67e22", "#b03a2e", "#5b1e15"], N=256),
        "c_main": '#0d1b2a', "c_div": '#c9381a', "c_fs": '#d97706',
        "bg": '#fdf6e3',
    },
}

ESTRATO_COLOR = {
    "I":   "#9bc4e2",
    "IV":  "#f4b860",
    "V":   "#7fbf7f",
    "VI":  "#e07a5f",
}


# ============================================================
# Helpers (copia del script anterior)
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


def draw_estratos_overlay(ax, estratos_dict, line_color='#444444', lw=1.0):
    for nombre, poly in estratos_dict.items():
        xs, ys = poly.exterior.xy
        ax.plot(xs, ys, color=line_color, lw=lw, alpha=0.5, zorder=5,
                linestyle='-')


def draw_scale_bar(ax, x0, y0, length=40):
    n_div = 4
    dx = length / n_div
    h = length * 0.05
    for i in range(n_div):
        color = 'black' if i % 2 == 0 else 'white'
        rect = Rectangle((x0 + i*dx, y0), dx, h,
                         facecolor=color, edgecolor='black', lw=0.8, zorder=10)
        ax.add_patch(rect)
    for i in range(n_div + 1):
        ax.plot([x0 + i*dx, x0 + i*dx],
                [y0, y0 - length*0.03], color='black', lw=0.8, zorder=10)
        ax.text(x0 + i*dx, y0 - length*0.13,
                f"{int(i*dx)}", ha='center', fontsize=7.5, zorder=10)
    ax.text(x0 + length/2, y0 + length*0.13, "Escala (m)",
            ha='center', fontsize=8, style='italic', zorder=10)


# ============================================================
# Cargar datos
# ============================================================
print("Cargando datos...")
pts, tri, m_r = read_med(MED_REF)
dispR = get_last(m_r, "DEPL"); epsR = get_last(m_r, "EPSI")
_, _, m_f = read_med(MED_FS)
dispF = get_last(m_f, "DEPL"); epsF = get_last(m_f, "EPSI")

uxR, uyR = dispR[:,0], dispR[:,1]
uxF, uyF = dispF[:,0], dispF[:,1]
umR = np.sqrt(uxR**2 + uyR**2)
umF = np.sqrt(uxF**2 + uyF**2)
dux = uxF - uxR; duy = uyF - uyR
umD = np.sqrt(dux**2 + duy**2)

gR = gamma_max(epsR); gF = gamma_max(epsF)
gD = np.maximum(gF - gR, 0.0)

ext = boundary(pts, tri)
poly_xy = domain_polygon(ext, pts)

dxf_data = parse_dxf(DXF)
estratos = dxf_data["estratos"]
terreno = dxf_data["terreno"]
tx, ty = terreno.xy

xmin, xmax = pts[:,0].min(), pts[:,0].max()
ymin, ymax = pts[:,1].min(), pts[:,1].max()
mx = 0.04*(xmax-xmin); my = 0.10*(ymax-ymin)


def setup_ax(ax, title, bg='#ffffff'):
    ax.set_aspect('equal')
    ax.set_xlim(xmin - mx, xmax + mx)
    ax.set_ylim(ymin - my, ymax + my)
    ax.set_xlabel('x [m]', fontsize=10)
    ax.set_ylabel('y [m]  (cota s.n.m.)', fontsize=10)
    ax.set_title(title, fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2, linestyle=':')
    ax.set_facecolor(bg)


def clip_to_domain(ax, tc):
    if poly_xy is None: return
    patch = PathPatch(MplPath(poly_xy), transform=ax.transData,
                      fc='none', ec='none')
    ax.add_patch(patch)
    if hasattr(tc, 'collections'):
        for c in tc.collections:
            c.set_clip_path(patch)
    else:
        tc.set_clip_path(patch)


# ============================================================
# Generadores de figuras
# ============================================================
def fig_desplazamiento(name, p):
    fig, ax = plt.subplots(figsize=(15, 6.5))
    vmax = np.percentile(umD*1000, 99) * 0.95
    levels = np.linspace(0, vmax, 80)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, umD*1000,
                        levels=levels, cmap=p["displ"], extend='max')
    clip_to_domain(ax, tc)
    ax.tricontour(pts[:,0], pts[:,1], tri, umD*1000,
                  levels=np.linspace(vmax*0.2, vmax, 8),
                  colors='#222', linewidths=0.3, alpha=0.45)
    draw_estratos_overlay(ax, estratos)
    ax.plot(tx, ty, color='black', lw=1.6, zorder=6)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δ|u| [mm]  (relativo a F=1.0)', fontsize=10)
    draw_scale_bar(ax, 5, 913, length=40)
    setup_ax(ax,
        f"Δ|u| - Desplazamiento por SRF (gravedad restada)  |  FS = {FS_VAL}\n"
        f"max = {umD.max()*1000:.1f} mm   --   Paleta: {p['label']}",
        bg=p["bg"])
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"v2_displ_{name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


def fig_gamma(name, p):
    fig, ax = plt.subplots(figsize=(15, 6.5))
    vmax = np.percentile(gD*100, 99) * 0.90
    levels = np.linspace(0, vmax, 80)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, gD*100,
                        levels=levels, cmap=p["gamma"], extend='max')
    clip_to_domain(ax, tc)
    ax.tricontour(pts[:,0], pts[:,1], tri, gD*100,
                  levels=np.linspace(vmax*0.3, vmax, 6),
                  colors='#400000', linewidths=0.4, alpha=0.5)
    draw_estratos_overlay(ax, estratos)
    ax.plot(tx, ty, color='black', lw=1.6, zorder=6)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δγ$_{max}$ [%]  (relativo a F=1.0)', fontsize=10)
    draw_scale_bar(ax, 5, 913, length=40)
    setup_ax(ax,
        f"Δγ$_{{max}}$ - Banda de cizalla por SRF (gravedad restada)  |  FS = {FS_VAL}\n"
        f"max = {gD.max()*100:.3f}%   --   Paleta: {p['label']}",
        bg=p["bg"])
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"v2_gamma_{name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


def fig_malla(name, p):
    fig, ax = plt.subplots(figsize=(16, 7))
    sc = 0.07 * min(xmax-xmin, ymax-ymin) / max(umD.max(), 1e-9)
    pts_def = pts.copy()
    pts_def[:,0] += sc * dux
    pts_def[:,1] += sc * duy

    ax.triplot(pts[:,0], pts[:,1], tri, color='#cccccc', lw=0.25, alpha=0.55)
    for nombre, poly in estratos.items():
        xs, ys = poly.exterior.xy
        color = ESTRATO_COLOR.get(nombre, '#888888')
        ax.fill(xs, ys, color=color, alpha=0.18, zorder=1,
                edgecolor='gray', lw=0.6)
    ax.plot(tx, ty, color='black', lw=1.8, zorder=6,
            label='Terreno original')

    tc = ax.tripcolor(pts_def[:,0], pts_def[:,1], tri, umD*1000,
                      shading='gouraud', cmap=p["mesh"], alpha=0.95)
    ax.triplot(pts_def[:,0], pts_def[:,1], tri, color='black',
               lw=0.25, alpha=0.5)
    for a, b in ext:
        ax.plot([pts_def[a,0], pts_def[b,0]],
                [pts_def[a,1], pts_def[b,1]],
                color='#400000', lw=1.4, zorder=7)

    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δ|u| [mm]', fontsize=10)
    draw_scale_bar(ax, 5, 913, length=40)

    legend_handles = [Patch(facecolor=ESTRATO_COLOR.get(n, '#888'),
                            alpha=0.4, edgecolor='gray',
                            label=f"Estrato {n}")
                      for n in estratos.keys()]
    legend_handles.append(plt.Line2D([], [], color='black', lw=1.8,
                                      label='Terreno original'))
    ax.legend(handles=legend_handles, loc='upper right',
              fontsize=8, framealpha=0.92)

    ax.text(0.02, 0.97, f"Amplificación ×{sc:.0f}",
            transform=ax.transAxes, va='top', ha='left',
            fontsize=11, fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
                      edgecolor='black', alpha=0.92))

    setup_ax(ax,
        f"Malla deformada por SRF (gravedad restada)  |  FS = {FS_VAL}   "
        f"Δ|u|max = {umD.max()*1000:.1f} mm\n"
        f"Paleta: {p['label']}",
        bg=p["bg"])
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"v2_mesh_{name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


def fig_curva(name, p):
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

    if 1.0 in F_ok:
        u1 = u_ok[F_ok == 1.0][0]
    elif F_ok[0] < 1.0 < F_ok[-1]:
        u1 = np.interp(1.0, F_ok, u_ok)
    else:
        u1 = u_ok[0]
    du_ok = u_ok - u1

    F_div = F_arr[ok_arr==0].min() if (ok_arr==0).any() else None
    FS = F_ok.max()

    fig, ax = plt.subplots(figsize=(11, 6.5))
    ax.plot(F_ok, du_ok, 'o-', color=p["c_main"], lw=2.4, ms=9,
            label='Δu (relativo a F=1.0)')
    if F_div is not None:
        ax.axvline(F_div, color=p["c_div"], ls='--', lw=2.2,
                   label=f'Divergencia F={F_div:.2f}')
    ax.axvline(FS, color=p["c_fs"], ls=':', lw=2.8, label=f'FS = {FS:.3f}')
    ax.axhline(0, color='gray', lw=0.6, alpha=0.5)
    ax.set_xlabel('Factor de reducción F', fontsize=12)
    ax.set_ylabel('Δu_max  [mm]   (relativo a F=1.0)', fontsize=12)
    ax.set_title(f"Curva de convergencia SRF - Talud Susana\n"
                 f"Paleta: {p['label']}",
                 fontsize=12, fontweight='bold')
    ax.grid(alpha=0.35, linestyle=':')
    ax.legend(loc='upper left', fontsize=11, framealpha=0.95)
    ax.set_facecolor(p["bg"])
    fig.tight_layout()
    out = os.path.join(OUT_DIR, f"v2_curva_{name.lower()}.png")
    fig.savefig(out, dpi=170, bbox_inches='tight')
    print(f"[OK] {out}")
    plt.close(fig)


# ============================================================
# Generar las 12 figuras
# ============================================================
for name, p in PALETAS.items():
    print(f"\n=== Paleta {name} ===")
    fig_desplazamiento(name, p)
    fig_gamma(name, p)
    fig_malla(name, p)
    fig_curva(name, p)

print("\n[DONE] 12 figuras generadas")
