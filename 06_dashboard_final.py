"""
Dashboard final del analisis SRF Slide2 benchmark con falla totalmente desarrollada.

Genera 2 figuras:
  fig_dashboard.png   -> 2x2 con: |u|@F=0.5, |u|@F=FS, Delta|u|, gamma_max
  fig_malla_deformada.png -> malla deformada amplificada visible

Estado en F=FS=1.09 (asintotico, u_max ~ 631 mm).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
import meshio

CASE = os.path.dirname(os.path.abspath(__file__))
FS_VAL = 1.09

# silueta del talud Slide2
TALUD_XY = [(20,20),(70,20),(70,35),(50,35),(30,25),(20,25),(20,20)]
TX = [p[0] for p in TALUD_XY]
TY = [p[1] for p in TALUD_XY]

# ----- colormap estilo Plaxis/RS2 -----
def cmap_rs2():
    return LinearSegmentedColormap.from_list('rs2', [
        (0.00, '#1a1aa0'),
        (0.10, '#0040ff'),
        (0.25, '#00aaff'),
        (0.40, '#00ffaa'),
        (0.55, '#80ff00'),
        (0.70, '#ffff00'),
        (0.82, '#ff8000'),
        (0.92, '#ff2000'),
        (1.00, '#800000'),
    ], N=256)

def read_med(p):
    m = meshio.read(p, file_format='med')
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            tri = cb.data[:, :3]; break
    return pts, tri, m.point_data

def pick(key, fields):
    for k, v in fields.items():
        if key in k.upper():
            return np.array(v)
    return None

print("[INFO] Lectura de campos F=0.5 (referencia) y F=1.09 (FS)...")
pts_r, tri_r, pd_r = read_med(os.path.join(CASE, "srf_ref_F100.rmed"))
pts,   tri,   pd_f = read_med(os.path.join(CASE, "srf_FS_F146.rmed"))

dispR = pick('DEPL', pd_r); epsR  = pick('EPSI', pd_r)
dispF = pick('DEPL', pd_f); epsF  = pick('EPSI', pd_f)

uxR, uyR = dispR[:, 0], dispR[:, 1]
uxF, uyF = dispF[:, 0], dispF[:, 1]

umagR = np.sqrt(uxR**2 + uyR**2)
umagF = np.sqrt(uxF**2 + uyF**2)
dux = uxF - uxR; duy = uyF - uyR
umagD = np.sqrt(dux**2 + duy**2)

def gamma_max(eps_arr):
    exx = eps_arr[:, 0]; eyy = eps_arr[:, 1]; exy = eps_arr[:, 3]
    return 2.0 * np.sqrt(((exx - eyy)/2)**2 + exy**2)

gR = gamma_max(epsR); gF = gamma_max(epsF)
gD = gF - gR

print("|u| F=0.5   max = {0:.1f} mm".format(umagR.max()*1000))
print("|u| F=1.09  max = {0:.1f} mm".format(umagF.max()*1000))
print("Du SRF      max = {0:.1f} mm".format(umagD.max()*1000))
print("gamma_max F=1.09  : {0:.4f} ({1:.1f}%)".format(gF.max(), gF.max()*100))
print("Delta_gamma max   : {0:.4f} ({1:.1f}%)".format(gD.max(), gD.max()*100))

# ----- Funcion helper de plot con clip al poligono -----
def plot_field(ax, pts, tri, field, title, cmap, units,
               vmin=None, vmax=None, show_mesh=False, fmt='.1f'):
    if vmin is None: vmin = 0.0
    if vmax is None: vmax = np.percentile(field, 99)
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, field,
                      shading='gouraud', cmap=cmap, vmin=vmin, vmax=vmax)
    # silueta morada
    ax.plot(TX, TY, color='#702070', lw=2.0)
    if show_mesh:
        ax.triplot(pts[:, 0], pts[:, 1], tri, color='k', lw=0.1, alpha=0.25)
    # clip
    patch = PathPatch(MplPath(TALUD_XY), transform=ax.transData, fc='none', ec='none')
    ax.add_patch(patch)
    tc.set_clip_path(patch)
    ax.set_aspect('equal')
    ax.set_xlim(19, 71); ax.set_ylim(19.5, 35.5)
    ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
    ax.set_title(title, fontweight='bold', fontsize=10)
    cbar = plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02)
    cbar.set_label(units, fontsize=9)
    return tc

# ====================================================
# Dashboard 2x2
# ====================================================
fig, axes = plt.subplots(2, 2, figsize=(17, 9))

# (1) |u| referencia F=0.5
plot_field(axes[0,0], pts, tri, umagR*1000,
           "|u|  bajo gravedad (F=0.5, casi elastico)\nmax = {0:.1f} mm".format(umagR.max()*1000),
           cmap='Blues', units='[mm]',
           vmin=0, vmax=umagR.max()*1000, show_mesh=True)

# (2) |u| en F=FS=1.09
plot_field(axes[0,1], pts, tri, umagF*1000,
           "|u|  en F = FS = {0:.2f} (colapso incipiente)\nmax = {1:.1f} mm".format(FS_VAL, umagF.max()*1000),
           cmap='Reds', units='[mm]',
           vmin=0, vmax=umagF.max()*1000*0.7, show_mesh=True)

# (3) Delta |u|
plot_field(axes[1,0], pts, tri, umagD*1000,
           "$\\Delta$|u| = u(F={0:.2f}) - u(F=0.5)  [INCREMENTO POR SRF]\nmax = {1:.1f} mm  --  superficie de falla aislada".format(FS_VAL, umagD.max()*1000),
           cmap='inferno_r', units='[mm]',
           vmin=0, vmax=umagD.max()*1000*0.7, show_mesh=True)

# (4) gamma_max
plot_field(axes[1,1], pts, tri, gF,
           "$\\gamma_{max}$ at F = FS  -  Maximum Shear Strain\n"
           + "max = {0:.3f} = {1:.1f}%  --  superficie de cizalla".format(gF.max(), gF.max()*100),
           cmap=cmap_rs2(), units='[-]',
           vmin=0, vmax=np.percentile(gF, 95))

fig.suptitle(
    "Slide2/RS2 Benchmark Ch.1 - SRF Code Aster (Mohr-Coulomb)  |  FS = " + str(FS_VAL)
    + "  |  Spencer = 0.986, RS2 SSR = 0.98",
    fontsize=13, fontweight='bold', y=1.00)
fig.tight_layout()
out = os.path.join(CASE, "fig_dashboard.png")
fig.savefig(out, dpi=140, bbox_inches='tight')
print("[OK]", out)

# ====================================================
# Malla deformada con escala visible (con triplot encima)
# ====================================================
fig2, axes2 = plt.subplots(1, 2, figsize=(17, 5.5))

# (a) F=0.5: deformacion gravitatoria amplificada 30x
sc1 = 30.0
pts_d1 = pts.copy()
pts_d1[:, 0] += sc1 * uxR
pts_d1[:, 1] += sc1 * uyR
ax = axes2[0]
ax.triplot(pts[:, 0], pts[:, 1], tri, color='#cccccc', lw=0.3)  # malla original
ax.plot(TX, TY, color='gray', lw=1.5, ls='--', label='Sin deformar')
tc = ax.tripcolor(pts_d1[:, 0], pts_d1[:, 1], tri, umagR*1000,
                  shading='gouraud', cmap='Blues')
ax.triplot(pts_d1[:, 0], pts_d1[:, 1], tri, color='black', lw=0.25, alpha=0.55)  # malla deformada
# Contorno deformado del talud
def contour_def(pts_def):
    out = []
    for x, y in TALUD_XY:
        d = np.hypot(pts[:,0]-x, pts[:,1]-y)
        i = np.argmin(d)
        out.append(pts_def[i])
    return np.array(out)
cd = contour_def(pts_d1)
ax.plot(cd[:, 0], cd[:, 1], color='#702070', lw=1.8)
ax.set_aspect('equal')
ax.set_xlim(15, 75); ax.set_ylim(17, 38)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title("F = 0.5 (referencia gravedad)\n"
             "Malla deformada x{0:.0f}  --  |u| max = {1:.1f} mm".format(sc1, umagR.max()*1000),
             fontweight='bold')
plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')

# (b) F=FS=1.09: deformacion al colapso amplificada 8x
sc2 = 8.0
pts_d2 = pts.copy()
pts_d2[:, 0] += sc2 * uxF
pts_d2[:, 1] += sc2 * uyF
ax = axes2[1]
ax.triplot(pts[:, 0], pts[:, 1], tri, color='#cccccc', lw=0.3)
ax.plot(TX, TY, color='gray', lw=1.5, ls='--', label='Sin deformar')
tc = ax.tripcolor(pts_d2[:, 0], pts_d2[:, 1], tri, umagF*1000,
                  shading='gouraud', cmap='Reds')
ax.triplot(pts_d2[:, 0], pts_d2[:, 1], tri, color='black', lw=0.3, alpha=0.6)  # malla deformada
cd2 = contour_def(pts_d2)
ax.plot(cd2[:, 0], cd2[:, 1], color='#702070', lw=2.0)
ax.set_aspect('equal')
ax.set_xlim(15, 75); ax.set_ylim(17, 38)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title("F = FS = {0:.2f} (colapso incipiente)\n"
             "Malla deformada x{1:.0f}  --  |u| max = {2:.0f} mm  --  MECANISMO DE FALLA".format(FS_VAL, sc2, umagF.max()*1000),
             fontweight='bold')
plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')

fig2.suptitle("Slide2/RS2 Benchmark - Malla deformada (Code Aster SRF, MC asociado, malla 606 nodos)",
              fontsize=13, fontweight='bold')
fig2.tight_layout()
out2 = os.path.join(CASE, "fig_malla_deformada.png")
fig2.savefig(out2, dpi=140, bbox_inches='tight')
print("[OK]", out2)

# ====================================================
# Vectores de desplazamiento - quiver estilo
# ====================================================
fig3, axes3 = plt.subplots(1, 2, figsize=(17, 5.5))

# Submuestreo regular para no saturar
def subsample_grid(pts_, ux_, uy_, umag_, nx=35, ny=12, x0=18, x1=72, y0=19, y1=36):
    from scipy.interpolate import LinearNDInterpolator
    xs = np.linspace(x0, x1, nx)
    ys = np.linspace(y0, y1, ny)
    XX, YY = np.meshgrid(xs, ys)
    fx = LinearNDInterpolator(pts_, ux_, fill_value=0.0)
    fy = LinearNDInterpolator(pts_, uy_, fill_value=0.0)
    fm = LinearNDInterpolator(pts_, umag_, fill_value=0.0)
    UX = fx(XX, YY); UY = fy(XX, YY); UM = fm(XX, YY)
    # mascara: solo dentro del poligono del talud
    talud_path = MplPath(TALUD_XY)
    pts_grid = np.column_stack([XX.ravel(), YY.ravel()])
    mask = talud_path.contains_points(pts_grid).reshape(XX.shape)
    UX = np.where(mask, UX, np.nan)
    UY = np.where(mask, UY, np.nan)
    UM = np.where(mask, UM, np.nan)
    return XX, YY, UX, UY, UM

# (a) F=0.5: vectores gravitatorios
ax = axes3[0]
ax.plot(TX, TY, color='#702070', lw=2.0, zorder=3)
# fondo: |u| en gris claro
tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, umagR*1000,
                  shading='gouraud', cmap='Blues', alpha=0.35)
patch = PathPatch(MplPath(TALUD_XY), transform=ax.transData, fc='none', ec='none')
ax.add_patch(patch); tc.set_clip_path(patch)
# quiver
XXr, YYr, UXr, UYr, UMr = subsample_grid(pts, uxR, uyR, umagR)
# normalizar para que la longitud sea proporcional pero visible
qR = ax.quiver(XXr, YYr, UXr, UYr, UMr*1000, cmap='Blues',
               scale=0.35, width=0.0015, headwidth=3.5, headlength=4,
               headaxislength=3.5,
               edgecolor='k', linewidth=0.15, zorder=4)
ax.set_aspect('equal')
ax.set_xlim(15, 75); ax.set_ylim(17, 38)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title("F = 0.5 (referencia gravedad)\n"
             "Vectores de desplazamiento  --  |u| max = {0:.1f} mm".format(umagR.max()*1000),
             fontweight='bold')
plt.colorbar(qR, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')

# (b) F=FS=1.09: vectores del mecanismo de falla
ax = axes3[1]
ax.plot(TX, TY, color='#702070', lw=2.0, zorder=3)
tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, umagF*1000,
                  shading='gouraud', cmap='Reds', alpha=0.35)
patch = PathPatch(MplPath(TALUD_XY), transform=ax.transData, fc='none', ec='none')
ax.add_patch(patch); tc.set_clip_path(patch)
XXf, YYf, UXf, UYf, UMf = subsample_grid(pts, uxF, uyF, umagF)
qF = ax.quiver(XXf, YYf, UXf, UYf, UMf*1000, cmap='Reds',
               scale=7.0, width=0.0015, headwidth=3.5, headlength=4,
               headaxislength=3.5,
               edgecolor='k', linewidth=0.15, zorder=4)
ax.set_aspect('equal')
ax.set_xlim(15, 75); ax.set_ylim(17, 38)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title("F = FS = {0:.2f} (colapso incipiente)\n"
             "Vectores de desplazamiento  --  |u| max = {1:.0f} mm".format(FS_VAL, umagF.max()*1000),
             fontweight='bold')
plt.colorbar(qF, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')

fig3.suptitle("Slide2/RS2 Benchmark - Vectores de desplazamiento (Code Aster SRF)",
              fontsize=13, fontweight='bold')
fig3.tight_layout()
out3 = os.path.join(CASE, "fig_vectores.png")
fig3.savefig(out3, dpi=140, bbox_inches='tight')
print("[OK]", out3)
