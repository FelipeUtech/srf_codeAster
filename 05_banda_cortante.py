"""
Banda cortante estilo RS2 Figura 1.3:
  - Contornos de deformacion cortante maxima (gamma_max) o de deformacion
    plastica equivalente.
  - Paleta azul -> verde -> amarillo -> rojo (estilo RS2 / Plaxis / Phase2)
  - Comparacion lado a lado con tabla del benchmark.
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import meshio

CASE = os.path.dirname(os.path.abspath(__file__))

# ---------- leer MED del FS ----------
def read_med(p):
    m = meshio.read(p, file_format='med')
    pts = m.points[:, :2]
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            tri = cb.data[:, :3]; break
    return pts, tri, m.point_data

pts_r, tri_r, pd_r = read_med(os.path.join(CASE, "srf_ref_F100.rmed"))
pts,   tri,   pd   = read_med(os.path.join(CASE, "srf_FS_F146.rmed"))
# (los nombres tienen sufijos legacy)

print("Campos REF:", list(pd_r.keys()))
print("Campos FS :", list(pd.keys()))

def pick(key_substr, fields):
    for k, v in fields.items():
        if key_substr in k.upper():
            return np.array(v)
    return None

disp   = pick('DEPL', pd)
disp_r = pick('DEPL', pd_r)
sigm   = pick('SIGM', pd)
eps    = pick('EPSI', pd)
eps_r  = pick('EPSI', pd_r)
vari   = pick('VARI', pd)

print("disp shape:", disp.shape if disp is not None else None)
print("sigm shape:", sigm.shape if sigm is not None else None)
print("eps  shape:", eps.shape  if eps  is not None else None)
print("vari shape:", vari.shape if vari is not None else None)

ux = disp[:, 0]; uy = disp[:, 1]
umag = np.sqrt(ux**2 + uy**2)

# ---------- deformacion cortante maxima ----------
# Aster D_PLAN guarda EPSI_NOEU como (EPXX, EPYY, EPZZ, EPXY, ...) normalmente
# (EPXY ya viene como 2*eps_xy o gamma_xy segun aster)
def shear_strain_max(eps_arr):
    """gamma_max = 2*sqrt( ((eps_xx - eps_yy)/2)^2 + eps_xy^2 )"""
    if eps_arr is None:
        return None
    # Asumimos columnas: EPXX, EPYY, EPZZ, EPXY (4 comps en 2D)
    # Si shape == (N, 4) o (N, 6) detectamos
    if eps_arr.shape[1] >= 4:
        exx = eps_arr[:, 0]
        eyy = eps_arr[:, 1]
        exy = eps_arr[:, 3]   # en Aster: tensor entero (eps_xy, no gamma_xy)
        gamma_max = 2.0 * np.sqrt(((exx - eyy)/2)**2 + exy**2)
        return gamma_max
    return None

gamma   = shear_strain_max(eps)
gamma_r = shear_strain_max(eps_r)
# Incremento: aisla la banda de cizalla del fondo gravitatorio
gamma_inc = gamma - gamma_r
print("gamma_max REF range:", gamma_r.min(), '-', gamma_r.max())
print("gamma_max FS  range:", gamma.min(),   '-', gamma.max())
print("gamma_max INC range:", gamma_inc.min(), '-', gamma_inc.max())

# Deformacion plastica equivalente (MC: V1)
if vari is not None and vari.ndim == 2:
    eq_plas = vari[:, 0]
    print("EPS_PLAS range:", eq_plas.min(), '-', eq_plas.max())
else:
    eq_plas = None

# ---------- figura estilo RS2 ----------
fig, ax = plt.subplots(figsize=(16, 5.5))

# Colormap estilo RS2/Phase2/Plaxis: azul oscuro -> cyan -> verde -> amarillo -> rojo
colors_rs2 = [
    (0.00, '#1a1aa0'),
    (0.10, '#0040ff'),
    (0.25, '#00aaff'),
    (0.40, '#00ffaa'),
    (0.55, '#80ff00'),
    (0.70, '#ffff00'),
    (0.82, '#ff8000'),
    (0.92, '#ff2000'),
    (1.00, '#800000'),
]
cm_rs2 = LinearSegmentedColormap.from_list('rs2', colors_rs2, N=256)

field = gamma_inc   # Incremento (FS - REF) aisla la banda de cizalla
field_name = ("Incremental Maximum Shear Strain "
              "$\\Delta\\gamma_{max} = \\gamma(F{=}FS) - \\gamma(F{=}0.5)$")

# Clip para destacar la banda: empezar en 0, terminar en p95
vmin = 0.0
vmax = max(np.percentile(field, 90), 1e-4)

tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, field,
                  shading='gouraud', cmap=cm_rs2, vmin=vmin, vmax=vmax)
# Contornos isolineas adicionales para resaltar la banda
ax.tricontour(pts[:, 0], pts[:, 1], tri, field,
              levels=np.linspace(vmin + 0.5*(vmax-vmin), vmax*1.5, 6),
              colors='#400000', linewidths=0.6, alpha=0.7)

# Contorno del talud (silueta morada estilo Slide2)
xy_outline = [(20,20),(70,20),(70,35),(50,35),(30,25),(20,25),(20,20)]
xs = [p[0] for p in xy_outline]
ys = [p[1] for p in xy_outline]
ax.plot(xs, ys, color='#702070', lw=2.5)

cbar = fig.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
cbar.set_label(field_name, fontsize=11)

ax.set_aspect('equal')
ax.set_xlabel('x [m]', fontsize=11)
ax.set_ylabel('y [m]', fontsize=11)
ax.set_xlim(19, 71)
ax.set_ylim(19.5, 35.5)
ax.set_facecolor('white')
ax.set_aspect('equal', adjustable='box')

# Enmascarar el area FUERA del poligono del talud
# El benchmark usa exactamente este contorno:
from matplotlib.patches import Polygon as MplPoly
xy_outline = [(20,20),(70,20),(70,35),(50,35),(30,25),(20,25),(20,20)]
# Dibujamos un poligono blanco grande que cubra todo MENOS el talud:
# (rectangulo exterior + poligono interior en orden inverso)
xmin, xmax = 15, 75
ymin, ymax = 15, 40
outer = [(xmin,ymin),(xmax,ymin),(xmax,ymax),(xmin,ymax)]
inner_rev = list(reversed(xy_outline))
mask_path = outer + [outer[0]] + inner_rev
codes = ([1] + [2]*(len(outer)-1) + [2]
         + [1] + [2]*(len(inner_rev)-1))
from matplotlib.path import Path as MplPath
verts = outer + [outer[0]] + inner_rev
codes_mpl = ([MplPath.MOVETO] + [MplPath.LINETO]*(len(outer)-1) + [MplPath.CLOSEPOLY]
             + [MplPath.MOVETO] + [MplPath.LINETO]*(len(inner_rev)-2) + [MplPath.CLOSEPOLY])
# mas simple: usar set_clip_path al tripcolor para limitar el render solo al poligono
from matplotlib.patches import PathPatch
talud_path = MplPath(xy_outline)
talud_patch = PathPatch(talud_path, transform=ax.transData, fc='none', ec='none')
ax.add_patch(talud_patch)
tc.set_clip_path(talud_patch)

title = ("Slide2/RS2 Benchmark Ch.1 - Banda cortante (Code Aster SRF, Mohr-Coulomb, $\\psi$=0)\n"
         "Incremento de deformación cortante máxima $\\Delta\\gamma_{max}$ = $\\gamma$(F=FS) - $\\gamma$(F=0.5)")
ax.set_title(title, fontsize=12, fontweight='bold', pad=10)
ax.set_xlabel('x [m]', fontsize=11)
ax.set_ylabel('y [m]', fontsize=11)

# Caja con comparacion FS
import importlib.util
# leer FS desde srf_results.txt
fs_value = "?"
try:
    with open(os.path.join(CASE, "srf_results.txt")) as f:
        lines = [l.strip() for l in f if l.strip() and not l.startswith('#')]
        for line in lines:
            parts = line.split()
            if parts[1] == '1':
                fs_value = parts[0]
except Exception:
    pass

cmp_text = (
    "$\\bf{FS\\ comparison}$\n"
    "Slide2 Spencer   = 0.986\n"
    "Slide2 GLE       = 0.986\n"
    "RS2 SSR (FEM)    = 0.98\n"
    "Bishop (Giam)    = 1.000\n"
    "Mean (33 samples)= 0.991\n"
    "$\\bf{Code\\ Aster = " + str(fs_value) + "}$"
)
ax.text(0.99, 0.97, cmp_text, fontsize=10, va='top', ha='right',
        transform=ax.transAxes, family='monospace',
        bbox=dict(boxstyle='round,pad=0.6', facecolor='white',
                  edgecolor='#702070', lw=1.5))

fig.tight_layout()
out = os.path.join(CASE, "fig_banda_cortante.png")
fig.savefig(out, dpi=170, bbox_inches='tight')
print("\n[OK]", out)

# ---------- segunda figura: lado a lado con benchmark ----------
fig2, axes2 = plt.subplots(1, 2, figsize=(16, 5.5))

# Panel izq: deformacion cortante con contornos suaves
ax = axes2[0]
tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, field,
                  shading='gouraud', cmap=cm_rs2, vmin=0, vmax=vmax)
ax.plot(xs, ys, color='#702070', lw=2.5)
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_xlim(18, 72); ax.set_ylim(18, 37)
ax.set_title('Code Aster SRF  -  $\\gamma_{max}$  -  FS = ' + str(fs_value),
             fontweight='bold')
fig2.colorbar(tc, ax=ax, shrink=0.8)

# Panel der: deformada amplificada
ax = axes2[1]
scale = 5.0
pts_d = pts.copy()
pts_d[:, 0] += scale * ux
pts_d[:, 1] += scale * uy
ax.triplot(pts[:, 0], pts[:, 1], tri, color='lightgray', lw=0.4)
ax.plot(xs, ys, color='lightgray', lw=1.5, ls='--')
tcD = ax.tripcolor(pts_d[:, 0], pts_d[:, 1], tri, umag*1000,
                   shading='gouraud', cmap='Reds')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_xlim(18, 72); ax.set_ylim(18, 37)
ax.set_title("Deformada en F=FS  (x{0:.0f})  |u| max = {1:.0f} mm".format(scale, umag.max()*1000),
             fontweight='bold')
fig2.colorbar(tcD, ax=ax, shrink=0.8).set_label('|u| [mm]')

fig2.suptitle("Slide2/RS2 Benchmark - SRF Code Aster", fontsize=13, fontweight='bold')
fig2.tight_layout()
out2 = os.path.join(CASE, "fig_banda_y_deformada.png")
fig2.savefig(out2, dpi=170, bbox_inches='tight')
print("[OK]", out2)
