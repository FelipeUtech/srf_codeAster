"""
Paleta PLAXIS-TIERRA: fusion de Plaxis (escala azul-rojo) con Minero (tierra).

Diseno:
  - Mantenemos la escala perceptual de Plaxis (azul-cyan-verde-amarillo-rojo)
    porque es la mas reconocible en FEM geotecnico
  - Lo "minero" se siente en:
      * fondo crema calido (no blanco frio)
      * sombras tierra en los azules (mas oceano/profundo, menos electrico)
      * naranjas/rojos con saturacion baja (cobre, no rojo digital)
      * linea del terreno marron oscuro (no negro)
      * estratos rellenos con tonos tierra (ya estan asi)
      * tipografia "calida" + cajas con borde sepia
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
# PALETA PLAXIS-TIERRA
# Manteniendo la escala azul-cyan-verde-amarillo-rojo de Plaxis
# pero con tonos suavizados/calidos al estilo minero
# ============================================================
PALETA = {
    "label": "PLAXIS-TIERRA (Plaxis × Minero)",
    "bg": "#f5ede0",               # crema calido (no blanco)
    "line_terreno": "#3a2410",     # marron oscuro (no negro)
    "line_strata":  "#6b4226",     # sepia para contornos de estrato
    "text_color": "#2b1d10",       # marron casi negro
    # Desplazamiento: azul oceano profundo -> turquesa -> verde tierra -> ambar -> cobre quemado
    "displ": LinearSegmentedColormap.from_list("plaxis_tierra_d", [
        (0.00, "#1a3a5c"),     # azul oceano profundo
        (0.12, "#2e6191"),     # azul medio
        (0.25, "#3a96b8"),     # turquesa suave
        (0.40, "#5fb591"),     # verde aguamarina tierra
        (0.55, "#a8c870"),     # verde-amarillo seco
        (0.70, "#e8c768"),     # ambar
        (0.82, "#d9863e"),     # naranja cobre
        (0.92, "#a93f1f"),     # rojo cobre
        (1.00, "#5c1a0a"),     # rojo cobre oscuro
    ], N=512),
    # gamma: misma escala pero comenzando mas oscura (campo nulo = fondo oscuro)
    "gamma": LinearSegmentedColormap.from_list("plaxis_tierra_g", [
        (0.00, "#0d2438"),     # azul casi negro (fondo)
        (0.10, "#1a3a5c"),     # azul oceano profundo
        (0.22, "#2e6191"),
        (0.36, "#3a96b8"),
        (0.50, "#5fb591"),
        (0.62, "#a8c870"),
        (0.74, "#e8c768"),
        (0.85, "#d9863e"),
        (0.94, "#a93f1f"),
        (1.00, "#5c1a0a"),
    ], N=512),
    # malla deformada: secuencial calido (blanco crema -> rojo cobre)
    "mesh": LinearSegmentedColormap.from_list("plaxis_tierra_m", [
        "#f5ede0", "#f0d9a8", "#e8b270", "#cd7e3e",
        "#a93f1f", "#5c1a0a"], N=256),
    # Colores curva
    "c_main": "#1a3a5c",   # azul oceano para la curva
    "c_div":  "#a93f1f",   # rojo cobre para divergencia
    "c_fs":   "#cd7e3e",   # cobre medio para FS
}

ESTRATO_COLOR = {
    "I":   "#a8c4dc",   # azul gris suave (bedrock)
    "IV":  "#e0a868",   # ocre cobre suavizado
    "V":   "#8fb87a",   # verde tierra
    "VI":  "#c97a5e",   # rojo cobre suavizado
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

def draw_estratos_overlay(ax):
    for nombre, poly in estratos.items():
        xs, ys = poly.exterior.xy
        ax.plot(xs, ys, color=PALETA["line_strata"], lw=1.0,
                alpha=0.55, zorder=5)

def draw_scale_bar(ax, x0, y0, length=40):
    n_div = 4
    dx = length / n_div
    h = length * 0.05
    for i in range(n_div):
        color = PALETA["line_terreno"] if i % 2 == 0 else PALETA["bg"]
        rect = Rectangle((x0 + i*dx, y0), dx, h,
                         facecolor=color,
                         edgecolor=PALETA["line_terreno"],
                         lw=0.8, zorder=10)
        ax.add_patch(rect)
    for i in range(n_div + 1):
        ax.plot([x0 + i*dx, x0 + i*dx],
                [y0, y0 - length*0.03],
                color=PALETA["line_terreno"], lw=0.8, zorder=10)
        ax.text(x0 + i*dx, y0 - length*0.13,
                f"{int(i*dx)}", ha='center', fontsize=7.5,
                color=PALETA["text_color"], zorder=10)
    ax.text(x0 + length/2, y0 + length*0.13, "Escala (m)",
            ha='center', fontsize=8, style='italic',
            color=PALETA["text_color"], zorder=10)

def setup_ax(ax, title):
    ax.set_aspect('equal')
    ax.set_xlim(xmin - mx, xmax + mx)
    ax.set_ylim(ymin - my, ymax + my)
    ax.set_xlabel('x [m]', fontsize=10, color=PALETA["text_color"])
    ax.set_ylabel('y [m]  (cota s.n.m.)', fontsize=10,
                  color=PALETA["text_color"])
    ax.set_title(title, fontweight='bold', fontsize=11,
                 color=PALETA["text_color"])
    ax.grid(alpha=0.18, linestyle=':', color=PALETA["line_strata"])
    ax.set_facecolor(PALETA["bg"])
    for spine in ax.spines.values():
        spine.set_color(PALETA["line_strata"])
    ax.tick_params(colors=PALETA["text_color"])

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


# ============================================================
# Generadores
# ============================================================
def fig_displ():
    fig, ax = plt.subplots(figsize=(15, 6.5))
    fig.patch.set_facecolor(PALETA["bg"])
    vmax = np.percentile(umD*1000, 99) * 0.95
    levels = np.linspace(0, vmax, 80)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, umD*1000,
                        levels=levels, cmap=PALETA["displ"], extend='max')
    clip_to_domain(ax, tc)
    ax.tricontour(pts[:,0], pts[:,1], tri, umD*1000,
                  levels=np.linspace(vmax*0.2, vmax, 8),
                  colors=PALETA["line_terreno"], linewidths=0.3, alpha=0.5)
    draw_estratos_overlay(ax)
    ax.plot(tx, ty, color=PALETA["line_terreno"], lw=1.8, zorder=6)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δ|u| [mm]  (relativo a F=1.0)', fontsize=10,
                   color=PALETA["text_color"])
    cbar.ax.tick_params(colors=PALETA["text_color"])
    draw_scale_bar(ax, 5, 913, length=40)
    setup_ax(ax,
        f"Δ|u| - Desplazamiento por SRF (gravedad restada)  |  FS = {FS_VAL}\n"
        f"max = {umD.max()*1000:.1f} mm   --   Paleta: {PALETA['label']}")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "v3_displ_plaxis_tierra.png")
    fig.savefig(out, dpi=170, bbox_inches='tight',
                facecolor=PALETA["bg"])
    print(f"[OK] {out}")
    plt.close(fig)


def fig_gamma():
    fig, ax = plt.subplots(figsize=(15, 6.5))
    fig.patch.set_facecolor(PALETA["bg"])
    vmax = np.percentile(gD*100, 99) * 0.90
    levels = np.linspace(0, vmax, 80)
    tc = ax.tricontourf(pts[:,0], pts[:,1], tri, gD*100,
                        levels=levels, cmap=PALETA["gamma"], extend='max')
    clip_to_domain(ax, tc)
    ax.tricontour(pts[:,0], pts[:,1], tri, gD*100,
                  levels=np.linspace(vmax*0.3, vmax, 6),
                  colors='#3a1a0a', linewidths=0.4, alpha=0.55)
    draw_estratos_overlay(ax)
    ax.plot(tx, ty, color=PALETA["line_terreno"], lw=1.8, zorder=6)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δγ$_{max}$ [%]  (relativo a F=1.0)', fontsize=10,
                   color=PALETA["text_color"])
    cbar.ax.tick_params(colors=PALETA["text_color"])
    draw_scale_bar(ax, 5, 913, length=40)
    setup_ax(ax,
        f"Δγ$_{{max}}$ - Banda de cizalla por SRF (gravedad restada)  |  FS = {FS_VAL}\n"
        f"max = {gD.max()*100:.3f}%   --   Paleta: {PALETA['label']}")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "v3_gamma_plaxis_tierra.png")
    fig.savefig(out, dpi=170, bbox_inches='tight',
                facecolor=PALETA["bg"])
    print(f"[OK] {out}")
    plt.close(fig)


def fig_malla():
    fig, ax = plt.subplots(figsize=(16, 7))
    fig.patch.set_facecolor(PALETA["bg"])
    sc = 0.07 * min(xmax-xmin, ymax-ymin) / max(umD.max(), 1e-9)
    pts_def = pts.copy()
    pts_def[:,0] += sc * dux
    pts_def[:,1] += sc * duy

    # Malla original gris sepia
    ax.triplot(pts[:,0], pts[:,1], tri, color='#bba88b',
               lw=0.25, alpha=0.45)
    # Estratos rellenos tierra
    for nombre, poly in estratos.items():
        xs, ys = poly.exterior.xy
        color = ESTRATO_COLOR.get(nombre, '#888888')
        ax.fill(xs, ys, color=color, alpha=0.22, zorder=1,
                edgecolor=PALETA["line_strata"], lw=0.6)
    # Terreno original (marron oscuro grueso)
    ax.plot(tx, ty, color=PALETA["line_terreno"], lw=2.0, zorder=6,
            label='Terreno original')

    # Malla deformada coloreada
    tc = ax.tripcolor(pts_def[:,0], pts_def[:,1], tri, umD*1000,
                      shading='gouraud', cmap=PALETA["mesh"], alpha=0.95)
    ax.triplot(pts_def[:,0], pts_def[:,1], tri,
               color=PALETA["line_terreno"], lw=0.25, alpha=0.5)
    for a, b in ext:
        ax.plot([pts_def[a,0], pts_def[b,0]],
                [pts_def[a,1], pts_def[b,1]],
                color='#3a1408', lw=1.5, zorder=7)

    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label('Δ|u| [mm]', fontsize=10, color=PALETA["text_color"])
    cbar.ax.tick_params(colors=PALETA["text_color"])
    draw_scale_bar(ax, 5, 913, length=40)

    legend_handles = [Patch(facecolor=ESTRATO_COLOR.get(n, '#888'),
                            alpha=0.45,
                            edgecolor=PALETA["line_strata"],
                            label=f"Estrato {n}")
                      for n in estratos.keys()]
    legend_handles.append(plt.Line2D([], [],
                                      color=PALETA["line_terreno"],
                                      lw=2.0, label='Terreno original'))
    leg = ax.legend(handles=legend_handles, loc='upper right',
                    fontsize=8, framealpha=0.92,
                    facecolor=PALETA["bg"],
                    edgecolor=PALETA["line_strata"])

    ax.text(0.02, 0.97, f"Amplificación ×{sc:.0f}",
            transform=ax.transAxes, va='top', ha='left',
            fontsize=11, fontweight='bold',
            color=PALETA["text_color"],
            bbox=dict(boxstyle='round,pad=0.4',
                      facecolor=PALETA["bg"],
                      edgecolor=PALETA["line_strata"],
                      lw=1.0, alpha=0.95))

    setup_ax(ax,
        f"Malla deformada por SRF (gravedad restada)  |  FS = {FS_VAL}   "
        f"Δ|u|max = {umD.max()*1000:.1f} mm\n"
        f"Paleta: {PALETA['label']}")
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "v3_mesh_plaxis_tierra.png")
    fig.savefig(out, dpi=170, bbox_inches='tight',
                facecolor=PALETA["bg"])
    print(f"[OK] {out}")
    plt.close(fig)


def fig_curva():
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
    fig.patch.set_facecolor(PALETA["bg"])
    ax.plot(F_ok, du_ok, 'o-', color=PALETA["c_main"], lw=2.4, ms=9,
            label='Δu (relativo a F=1.0)',
            markeredgecolor=PALETA["line_terreno"],
            markeredgewidth=0.6)
    if F_div is not None:
        ax.axvline(F_div, color=PALETA["c_div"], ls='--', lw=2.2,
                   label=f'Divergencia F={F_div:.2f}')
    ax.axvline(FS, color=PALETA["c_fs"], ls=':', lw=2.8,
               label=f'FS = {FS:.3f}')
    ax.axhline(0, color=PALETA["line_strata"], lw=0.6, alpha=0.4)
    ax.set_xlabel('Factor de reducción F', fontsize=12,
                  color=PALETA["text_color"])
    ax.set_ylabel('Δu_max  [mm]   (relativo a F=1.0)', fontsize=12,
                  color=PALETA["text_color"])
    ax.set_title(f"Curva de convergencia SRF - Talud Susana\n"
                 f"Paleta: {PALETA['label']}",
                 fontsize=12, fontweight='bold',
                 color=PALETA["text_color"])
    ax.grid(alpha=0.25, linestyle=':', color=PALETA["line_strata"])
    leg = ax.legend(loc='upper left', fontsize=11, framealpha=0.95,
                    facecolor=PALETA["bg"],
                    edgecolor=PALETA["line_strata"])
    ax.set_facecolor(PALETA["bg"])
    for spine in ax.spines.values():
        spine.set_color(PALETA["line_strata"])
    ax.tick_params(colors=PALETA["text_color"])
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "v3_curva_plaxis_tierra.png")
    fig.savefig(out, dpi=170, bbox_inches='tight',
                facecolor=PALETA["bg"])
    print(f"[OK] {out}")
    plt.close(fig)


# Generar
print(f"\n=== Paleta {PALETA['label']} ===")
fig_displ()
fig_gamma()
fig_malla()
fig_curva()
print("\n[DONE]")
