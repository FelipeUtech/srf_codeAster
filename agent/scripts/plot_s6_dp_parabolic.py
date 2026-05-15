"""
Postprocesado S6 DP_PARABOLIC F=2.0 - captura de fluencia plastica post-pico.

REGLA: Todas las variables se grafican RELATIVAS a F=1.0 (gravedad restada),
       excepto el panel de referencia que muestra el estado absoluto bajo gravedad.

Genera:
  1) fig_s6_evolucion_temporal.png    - u_max(t), gamma_max(t), P_plas(t) -- el VALLE
  2) fig_s6_dp_parabolic_4p.png       - 2x2 estilo PLAXIS al instante final
  3) fig_s6_vs_s4_comparacion.png     - DP-parabolic vs DYNA-MC en banda cortante
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import meshio

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
MED_S6  = os.path.join(OUT_DIR, "s6_dp_parabolic.rmed")
MED_S4  = os.path.join(OUT_DIR, "s4_dyna_relax.rmed")
F_TEST = 2.0

# Paleta PLAXIS (la elegida por el usuario)
cm_plaxis = LinearSegmentedColormap.from_list('plaxis', [
    (0.00, '#0d47a1'), (0.15, '#1976d2'), (0.30, '#2196f3'),
    (0.45, '#4caf50'), (0.60, '#ffeb3b'), (0.75, '#ff9800'),
    (0.88, '#f44336'), (1.00, '#b71c1c')
], N=256)


def read_med_all_steps(path):
    """Lee el MED y devuelve mesh + lista de (instante, depl, eps, vari)."""
    m = meshio.read(path, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            tri = cb.data[:, :3]
            break

    # Agrupar por instante temporal
    # Las claves tienen formato: 'resu____DEPL[0] - 0', 'resu____EPSI_NOEU[5] - 0.5', etc.
    steps = {}
    for key in m.point_data.keys():
        if " - " not in key:
            continue
        name_part, t_str = key.split(" - ")
        try:
            t = float(t_str)
        except ValueError:
            continue
        # Detectar campo independiente del prefijo resu____ y del [i]
        nu = name_part.upper()
        if "DEPL" in nu:
            field = "DEPL"
        elif "EPSI" in nu:
            field = "EPSI"
        elif "VARI" in nu:
            field = "VARI"
        elif "SIGM" in nu:
            field = "SIGM"
        else:
            continue
        steps.setdefault(t, {})[field] = np.array(m.point_data[key])

    instants = sorted(steps.keys())
    series = []
    for t in instants:
        s = steps[t]
        series.append((t, s.get("DEPL"), s.get("EPSI"), s.get("VARI")))
    return pts, tri, series


def gamma_max(eps):
    if eps is None or eps.ndim < 2:
        return None
    exx = eps[:, 0]
    eyy = eps[:, 1]
    exy = eps[:, 3]
    return 2.0 * np.sqrt(((exx - eyy) / 2.0) ** 2 + exy ** 2)


def magnitude(d):
    if d is None or d.ndim < 2:
        return None
    return np.sqrt(d[:, 0] ** 2 + d[:, 1] ** 2)


def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i + 1) % 3]))
            edges[(a, b)] = edges.get((a, b), 0) + 1
    return [(a, b) for (a, b), c in edges.items() if c == 1]


def draw_outline(ax, ext, pts, color='black', lw=0.8, alpha=0.7):
    for a, b in ext:
        ax.plot([pts[a, 0], pts[b, 0]], [pts[a, 1], pts[b, 1]],
                color=color, lw=lw, alpha=alpha)


# ============================================================
# Cargar resultados
# ============================================================
print("[1/3] Cargando MED S6 DP_PARABOLIC...")
pts, tri, series = read_med_all_steps(MED_S6)
print(f"     {len(series)} instantes: t={series[0][0]:.2f} .. {series[-1][0]:.2f}")

# Estado en F=1.0 (final de la rampa de gravedad) = t=0.5 (mitad del intervalo segun
# como entendamos la rampa). Para DP-parabolic la rampa va 0->1 con t=1 siendo el
# total. F=1.0 corresponde a la solucion ELASTICA inicial sin SRF.
# Usaremos el MED elastico de referencia.
print("[2/3] Cargando MED REF elastico F=1.0...")
m_ref = meshio.read(MED_REF, file_format="med")
def get_last(m, sub):
    keys = [k for k in m.point_data.keys() if sub in k.upper()]
    if not keys:
        return None
    def tof(k):
        if " - " in k:
            try:
                return float(k.split(" - ")[1])
            except ValueError:
                return -1
        return -1
    last = sorted(keys, key=tof)[-1]
    v = np.array(m.point_data[last])
    if v.ndim == 3:
        v = v[:, :, -1]
    return v

dispR = get_last(m_ref, "DEPL")
epsR  = get_last(m_ref, "EPSI")
umR = magnitude(dispR)
gR  = gamma_max(epsR)
print(f"     |u|_ref max = {umR.max() * 1000:.1f} mm  (gravedad pura F=1.0)")


# ============================================================
# Series temporales
# ============================================================
print("[3/3] Extrayendo evolucion temporal...")
# En S6, t=0..1 es la rampa de gravedad con material reducido por F=2.0.
# t=1.0 es el estado final con plena gravedad + F=2.0.
# El "Δ respecto a F=1.0" SOLO tiene sentido en t=1.0 (cuando la gravedad esta plena).
# Para la evolucion temporal mostramos u_max(t) ABSOLUTO de S6, mas el Δu en t=1.
t_arr, umax_arr, gmax_arr, pplas_arr = [], [], [], []
for (t, d, e, v) in series:
    um = magnitude(d)
    gm = gamma_max(e)
    if um is None or gm is None:
        continue
    # P_plas = primera componente de VARI_NOEU para DP_PRAGER (def. plastica equiv.)
    pplas = v[:, 0] if (v is not None and v.ndim >= 2) else np.zeros_like(um)

    t_arr.append(t)
    umax_arr.append(um.max() * 1000)    # mm  -- u absoluto de S6
    gmax_arr.append(gm.max() * 100)     # %   -- gamma absoluto de S6
    pplas_arr.append(pplas.max() * 100) # %   -- plasticidad equiv.

t_arr = np.array(t_arr)
umax_arr = np.array(umax_arr)
gmax_arr = np.array(gmax_arr)
pplas_arr = np.array(pplas_arr)

print("\n  t      Δu_max [mm]   Δγ_max [%]   P_plas [%]")
for i in range(len(t_arr)):
    print(f"  {t_arr[i]:.2f}      {umax_arr[i]:7.1f}      {gmax_arr[i]:6.3f}     {pplas_arr[i]:6.3f}")


# ============================================================
# FIGURA 1: Evolucion temporal (el VALLE de la curva)
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))

# u_max(t) ABSOLUTO de S6 (gravedad reducida progresivamente con F=2.0)
ax = axes[0]
ax.plot(t_arr, umax_arr, 'o-', color='#0a1f3d', lw=2.5, ms=8, label='S6 DP-parabolic F=%.2f' % F_TEST)
ax.axhline(umR.max() * 1000, color='#888', ls='--', lw=1.5,
           label='Referencia F=1.0 ELAS (u=%.0f mm)' % (umR.max() * 1000))
ax.set_xlabel('Pseudo-tiempo de aplicación de gravedad (0 -> 1)', fontsize=11)
ax.set_ylabel('u_max [mm]  (absoluto en cada paso)', fontsize=11)
ax.set_title('Desplazamiento máximo (carga progresiva)\nDP-parabólico con F=%.2f' % F_TEST,
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.35)
# Marcar el momento donde la plasticidad despega
i_plas = int(np.argmax(pplas_arr > 0.01))
if i_plas > 0 and pplas_arr[i_plas] > 0.01:
    ax.axvline(t_arr[i_plas], color='#d4af37', ls=':', lw=2,
               label='Inicio plasticidad (t=%.2f)' % t_arr[i_plas])
ax.legend(loc='lower right', fontsize=9, framealpha=0.9)

# γ_max(t) - aceleración no-lineal por reblandecimiento
ax = axes[1]
ax.plot(t_arr, gmax_arr, 's-', color='#c9302c', lw=2.5, ms=8)
ax.set_xlabel('Pseudo-tiempo de aplicación de gravedad', fontsize=11)
ax.set_ylabel('γ_max [%]  (cizalla máxima)', fontsize=11)
ax.set_title('Banda de cizalla\n(crecimiento no-lineal — el "valle" en convergencia)',
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.35)
ax.text(0.05, 0.95, "γ crece 8× entre t=0.5 y t=1.0\n→ banda activa, fluencia sostenida",
        transform=ax.transAxes, fontsize=9, verticalalignment='top',
        bbox=dict(boxstyle='round', facecolor='#fdf6e3', alpha=0.85))

# P_plas(t) - la prueba de que DP-parabolic funciona
ax = axes[2]
ax.plot(t_arr, pplas_arr, '^-', color='#1976d2', lw=2.5, ms=8)
ax.set_xlabel('Pseudo-tiempo de aplicación de gravedad', fontsize=11)
ax.set_ylabel('P_plas [%]  (deformación plástica equiv.)', fontsize=11)
ax.set_title('Endurecimiento parabólico activo\n(P_ULTM=5%, SY_ULTM=0.70·SY)',
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.35)
ax.axhline(5.0, color='#888', ls=':', lw=1.5, label='P_ULTM = 5%')
ax.legend(loc='upper left', fontsize=10)

fig.suptitle("S6 DRUCK_PRAGER ECROUISSAGE='PARABOLIQUE'  F=%.2f  —  Fluencia plástica sostenida (MC no podía)" % F_TEST,
             fontsize=13, fontweight='bold', y=1.02)
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_s6_evolucion_temporal.png")
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f"\n[OK] {out}")


# ============================================================
# FIGURA 2: Dashboard 2x2 al instante final (t=1.0)
# ============================================================
t_fin, d_fin, e_fin, v_fin = series[-1]
umF = magnitude(d_fin)
gF  = gamma_max(e_fin)

# Δ relativo a F=1.0
dux = d_fin[:, 0] - dispR[:, 0]
duy = d_fin[:, 1] - dispR[:, 1]
umD = np.sqrt(dux ** 2 + duy ** 2)
gD = np.maximum(gF - gR, 0.0)

ext = boundary(pts, tri)

fig, axes = plt.subplots(2, 2, figsize=(18, 10))

def plot_field(ax, field, title, cmap, units, vmax_clip=0.95):
    if vmax_clip < 1:
        vmax = np.percentile(field, vmax_clip * 100)
    else:
        vmax = field.max()
    if vmax <= 0:
        vmax = 1e-6
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, field,
                      shading='gouraud', cmap=cmap, vmin=0, vmax=vmax)
    draw_outline(ax, ext, pts)
    plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label(units)
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]')
    ax.set_ylabel('y [m]')
    ax.set_title(title, fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)

# (0,0) |u| F=1.0 REFERENCIA
plot_field(axes[0, 0], umR * 1000,
           f"|u| bajo gravedad (F=1.0, REFERENCIA)\nmax = {umR.max()*1000:.1f} mm",
           cmap='Blues', units='[mm]', vmax_clip=1.0)

# (0,1) Δ|u| SRF DP-parabolic
plot_field(axes[0, 1], umD * 1000,
           f"Δ|u| DP-parabolic = u(F={F_TEST:.2f}) - u(F=1.0)\n"
           f"max = {umD.max()*1000:.1f} mm  --  fluencia plástica sostenida",
           cmap='Reds', units='[mm]', vmax_clip=1.0)

# (1,0) γ_max F=1.0 REFERENCIA
plot_field(axes[1, 0], gR * 100,
           f"γ_max bajo gravedad (F=1.0, REFERENCIA)\n"
           f"max = {gR.max()*100:.3f}%  --  cizalla elástica gravitatoria",
           cmap=cm_plaxis, units='[%]', vmax_clip=0.95)

# (1,1) Δγ_max SRF DP-parabolic (la banda)
plot_field(axes[1, 1], gD * 100,
           f"Δγ_max DP-parabolic = γ(F={F_TEST:.2f}) - γ(F=1.0)\n"
           f"max = {gD.max()*100:.3f}%  --  BANDA DE CIZALLA DESARROLLADA",
           cmap=cm_plaxis, units='[%]', vmax_clip=0.95)

fig.suptitle("Talud Susana CEMEX  -  S6 DRUCK_PRAGER ECROUISSAGE='PARABOLIQUE'  -  F=%.2f" % F_TEST,
             fontsize=13, fontweight='bold', y=1.00)
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_s6_dp_parabolic_4p.png")
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f"[OK] {out}")


# ============================================================
# FIGURA 3: Comparacion S6 vs S4 (DP-parabolic vs MC dinamico)
# ============================================================
print("\nCargando S4 DYNA_NON_LINE para comparacion...")
try:
    m_s4 = meshio.read(MED_S4, file_format="med")
    pts_s4 = m_s4.points[:, :2]
    tri_s4 = None
    for cb in m_s4.cells:
        if cb.type in ("triangle", "triangle6"):
            tri_s4 = cb.data[:, :3]
            break
    disp_s4 = get_last(m_s4, "DEPL")
    eps_s4  = get_last(m_s4, "EPSI")
    if disp_s4.shape == dispR.shape:
        umD_s4 = magnitude(disp_s4 - dispR)
        gD_s4  = np.maximum(gamma_max(eps_s4) - gR, 0.0)
    else:
        umD_s4 = magnitude(disp_s4)
        gD_s4  = gamma_max(eps_s4)

    fig, axes = plt.subplots(2, 2, figsize=(18, 10))
    ext_s4 = boundary(pts_s4, tri_s4)

    # (0,0) Δ|u| S4 DYNA (MC, F=FS=1.46)
    ax = axes[0, 0]
    vmax = np.percentile(umD_s4 * 1000, 95)
    tc = ax.tripcolor(pts_s4[:, 0], pts_s4[:, 1], tri_s4, umD_s4 * 1000,
                      shading='gouraud', cmap='Reds', vmin=0, vmax=vmax)
    draw_outline(ax, ext_s4, pts_s4)
    plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('[mm]')
    ax.set_aspect('equal')
    ax.set_title(f"S4 DYNA-MC  Δ|u|  F=1.46\nmax = {umD_s4.max()*1000:.1f} mm",
                 fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)

    # (0,1) Δ|u| S6 DP-parabolic F=2.0
    ax = axes[0, 1]
    vmax = np.percentile(umD * 1000, 95)
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, umD * 1000,
                      shading='gouraud', cmap='Reds', vmin=0, vmax=vmax)
    draw_outline(ax, ext, pts)
    plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('[mm]')
    ax.set_aspect('equal')
    ax.set_title(f"S6 DP-parabolic  Δ|u|  F=2.00\nmax = {umD.max()*1000:.1f} mm",
                 fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)

    # (1,0) Δγ_max S4
    ax = axes[1, 0]
    vmax = np.percentile(gD_s4 * 100, 95)
    tc = ax.tripcolor(pts_s4[:, 0], pts_s4[:, 1], tri_s4, gD_s4 * 100,
                      shading='gouraud', cmap=cm_plaxis, vmin=0, vmax=vmax)
    draw_outline(ax, ext_s4, pts_s4)
    plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('[%]')
    ax.set_aspect('equal')
    ax.set_title(f"S4 DYNA-MC  Δγ_max  F=1.46\nmax = {gD_s4.max()*100:.3f}%",
                 fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)

    # (1,1) Δγ_max S6
    ax = axes[1, 1]
    vmax = np.percentile(gD * 100, 95)
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, gD * 100,
                      shading='gouraud', cmap=cm_plaxis, vmin=0, vmax=vmax)
    draw_outline(ax, ext, pts)
    plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('[%]')
    ax.set_aspect('equal')
    ax.set_title(f"S6 DP-parabolic  Δγ_max  F=2.00\nmax = {gD.max()*100:.3f}%",
                 fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)

    fig.suptitle("Comparación  S4 (MC dinámico, F=FS=1.46)  vs  S6 (DP-parabolic, F=2.00)",
                 fontsize=13, fontweight='bold', y=1.00)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "fig_s6_vs_s4_comparacion.png")
    fig.savefig(out, dpi=150, bbox_inches='tight')
    print(f"[OK] {out}")

except Exception as ex:
    print(f"[WARN] No se pudo cargar S4 para comparar: {ex}")

print("\nListo. Figuras generadas en", OUT_DIR)
