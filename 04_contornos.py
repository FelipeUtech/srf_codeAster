"""
Contornos de desplazamiento y deformacion plastica:
  - F=1.0  (estado bajo gravedad, sin reduccion)
  - F=1.46 (estado de FS por SRF)
  - DELTA  (FS - REF)  -> incremento aislado por reduccion de resistencia
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import meshio

CASE = os.path.dirname(os.path.abspath(__file__))

# ---------------- lectura ----------------
def read_med(path):
    m = meshio.read(path, file_format='med')
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle", "triangle6"):
            tri = cb.data[:, :3]
            break
    fields = {}
    for k, v in m.point_data.items():
        v = np.array(v)
        fields[k] = v
    return pts, tri, fields, m

print("[INFO] Leyendo F=1.0 y F=1.46...")
pts_r, tri_r, fr, mref = read_med(os.path.join(CASE, "srf_ref_F100.rmed"))
pts_f, tri_f, ff, mfs  = read_med(os.path.join(CASE, "srf_FS_F146.rmed"))

print("Campos REF:", list(fr.keys()))
print("Campos FS :", list(ff.keys()))

def pick_disp(fields):
    for k, v in fields.items():
        if "DEPL" in k.upper():
            return v
    return None

def pick_vari(fields):
    for k, v in fields.items():
        # En Drucker-Prager Aster: V1=p_plastica, V2=eq_plastica, V3=indicador
        if "VARI" in k.upper():
            return v
    return None

disp_r = pick_disp(fr)
disp_f = pick_disp(ff)
vari_f = pick_vari(ff)

# meshio en MED retorna desplazamiento como (N, 3) (X, Y, Z) o (N, 2)
print("disp_ref shape:", disp_r.shape if disp_r is not None else None)
print("disp_FS  shape:", disp_f.shape if disp_f is not None else None)
if vari_f is not None:
    print("vari_FS  shape:", vari_f.shape)

# Tomar componentes
def uxy(d):
    if d.ndim == 2 and d.shape[1] >= 2:
        return d[:, 0], d[:, 1]
    return d, np.zeros_like(d)

ux_r, uy_r = uxy(disp_r)
ux_f, uy_f = uxy(disp_f)

# Si los dos mallados tienen mismos nodos (mismo orden):
if pts_r.shape == pts_f.shape and np.allclose(pts_r, pts_f, atol=1e-9):
    same_mesh = True
    print("[OK] Mallas identicas")
else:
    same_mesh = False
    print("[WARN] Mallas distintas, se reinterpolara")

if same_mesh:
    dux = ux_f - ux_r
    duy = uy_f - uy_r
else:
    # interpolar REF sobre malla FS
    from scipy.interpolate import LinearNDInterpolator
    interp_x = LinearNDInterpolator(pts_r, ux_r, fill_value=0.0)
    interp_y = LinearNDInterpolator(pts_r, uy_r, fill_value=0.0)
    dux = ux_f - interp_x(pts_f)
    duy = uy_f - interp_y(pts_f)

umag_r = np.sqrt(ux_r**2 + uy_r**2)
umag_f = np.sqrt(ux_f**2 + uy_f**2)
umag_d = np.sqrt(dux**2 + duy**2)

print("\nRangos (mm):")
print("  |u| F=1.0  : max={0:.1f}".format(umag_r.max()*1000))
print("  |u| F=1.46 : max={0:.1f}".format(umag_f.max()*1000))
print("  |Du| SRF   : max={0:.1f}".format(umag_d.max()*1000))

# Variable interna - deformacion plastica equivalente (V2 en DRUCK_PRAGER)
if vari_f is not None and vari_f.ndim == 2 and vari_f.shape[1] >= 2:
    eps_plas = vari_f[:, 1]   # V2 = deformacion plastica equivalente
elif vari_f is not None:
    eps_plas = np.array(vari_f).flatten()
else:
    eps_plas = None

# ---------------- figura compuesta 2x2 ----------------
fig, axes = plt.subplots(2, 2, figsize=(16, 9))

def plot_field(ax, pts, tri, field, title, cmap='RdYlBu_r', units='mm',
               factor=1000, show_mesh=False):
    val = field * factor if units == 'mm' else field
    tc = ax.tripcolor(pts[:, 0], pts[:, 1], tri, val,
                      shading='gouraud', cmap=cmap)
    if show_mesh:
        ax.triplot(pts[:, 0], pts[:, 1], tri, color='k', lw=0.15, alpha=0.4)
    cbar = fig.colorbar(tc, ax=ax, shrink=0.85)
    cbar.set_label(units)
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]')
    ax.set_ylabel('y [m]')
    ax.set_title(title, fontweight='bold')

# 1) Desplazamiento bajo gravedad (REF, F=1.0)
plot_field(axes[0, 0], pts_f, tri_f, umag_r,
           "|u| bajo gravedad (F=1.0, material original)\nmax = {0:.1f} mm".format(umag_r.max()*1000),
           cmap='Blues', units='mm', factor=1000, show_mesh=True)

# 2) Desplazamiento en F=FS (1.46)
plot_field(axes[0, 1], pts_f, tri_f, umag_f,
           "|u| en F=FS=1.09 (resistencia reducida)\nmax = {0:.1f} mm".format(umag_f.max()*1000),
           cmap='Reds', units='mm', factor=1000, show_mesh=True)

# 3) Delta u - INCREMENTO por reduccion (esto es lo que pediste)
plot_field(axes[1, 0], pts_f, tri_f, umag_d,
           "$\\Delta$|u| = u(F=1.09) - u(F=1.0)  [INCREMENTO POR SRF]\n"
           "max = {0:.1f} mm  --  superficie de falla aislada".format(umag_d.max()*1000),
           cmap='inferno_r', units='mm', factor=1000, show_mesh=True)

# 4) Deformacion plastica equivalente
if eps_plas is not None:
    title4 = (r"Deformacion plastica equivalente $\epsilon^{plast}_{eq}$ en F=FS"
              + "\nmax = {0:.4f}  --  superficie de cizalla".format(eps_plas.max()))
    plot_field(axes[1, 1], pts_f, tri_f, eps_plas,
               title4,
               cmap='hot_r', units='', factor=1, show_mesh=False)
else:
    axes[1, 1].text(0.5, 0.5, '(VARI no disponible)', ha='center',
                    transform=axes[1, 1].transAxes)
    axes[1, 1].set_axis_off()

fig.suptitle("Slide2/RS2 Benchmark - SRF Code Aster (Mohr-Coulomb)  |  FS = 1.09",
             fontsize=14, fontweight='bold', y=1.00)
fig.tight_layout()
out = os.path.join(CASE, "fig_contornos.png")
fig.savefig(out, dpi=150, bbox_inches='tight')
print("\n[OK] {0}".format(out))

# ---------------- figura malla deformada amplificada ----------------
fig2, axes2 = plt.subplots(1, 2, figsize=(16, 6))

# (a) Malla en F=1.0 deformada (escala visible)
scale1 = 50.0
pts_def1 = pts_f.copy()
pts_def1[:, 0] += scale1 * ux_r
pts_def1[:, 1] += scale1 * uy_r
ax = axes2[0]
ax.triplot(pts_f[:, 0], pts_f[:, 1], tri_f, color='lightgray', lw=0.4)
tc = ax.tripcolor(pts_def1[:, 0], pts_def1[:, 1], tri_f, umag_r*1000,
                  shading='gouraud', cmap='Blues')
fig2.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_title("F=1.0 (gravedad sobre material original)\n"
             "Deformada x{0:.0f}".format(scale1), fontweight='bold')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# (b) Malla en F=1.46 deformada (escala que muestre el bloque deslizante)
scale2 = 5.0
pts_def2 = pts_f.copy()
pts_def2[:, 0] += scale2 * ux_f
pts_def2[:, 1] += scale2 * uy_f
ax = axes2[1]
ax.triplot(pts_f[:, 0], pts_f[:, 1], tri_f, color='lightgray', lw=0.4)
tc = ax.tripcolor(pts_def2[:, 0], pts_def2[:, 1], tri_f, umag_f*1000,
                  shading='gouraud', cmap='Reds')
fig2.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_title("F=FS=1.09 (colapso incipiente)\n"
             "Deformada x{0:.0f}  --  mecanismo de falla".format(scale2),
             fontweight='bold')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

fig2.tight_layout()
out2 = os.path.join(CASE, "fig_deformada.png")
fig2.savefig(out2, dpi=150, bbox_inches='tight')
print("[OK] {0}".format(out2))
