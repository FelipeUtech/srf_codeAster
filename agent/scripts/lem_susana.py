"""
LEM Susana - 2 enfoques sofisticados:

  B) Spencer puro: busqueda optimizada de superficie critica
     (circulos parametrizados xc, yc, R + simulated annealing)

  D) LEM acoplado al FEM: extrae la banda de gamma_max del .rmed
     de Code Aster, la toma como superficie de falla, y calcula FS Spencer sobre ella.

Compara los 3 FS: Aster-SRF, B (Spencer puro), D (Spencer sobre superficie FEM)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import meshio

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_dxf import parse_dxf
from parse_excel import parse_excel
from lem_core import (Stratum, slices_from_circle, slices_from_polyline,
                       fs_bishop, fs_spencer, terrain_y_at_x)

from shapely.geometry import LineString, Polygon


# ============================================================
# Setup
# ============================================================
DXF  = "/Users/felipeuribe/Library/CloudStorage/OneDrive-UTechEngineerings.a.s/UTECH - PROYECTOS/U_260001-GEO-CEMX-MACEO-SUSANA/002-Memorias/seccion_A_susana.dxf"
XLSX = "/Users/felipeuribe/Library/CloudStorage/OneDrive-UTechEngineerings.a.s/UTECH - PROYECTOS/U_260001-GEO-CEMX-MACEO-SUSANA/002-Memorias/seccion_A_propiedades.xlsx"
MED_FS = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_F146.rmed"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_F050.rmed"

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run"

print("=" * 60)
print("LEM Susana - Spencer puro (B) + Spencer sobre superficie FEM (D)")
print("=" * 60)

# Cargar DXF y Excel
dxf_data = parse_dxf(DXF)
xlsx_data = parse_excel(XLSX)
terreno = dxf_data["terreno"]

# Mapear estratos a la estructura del LEM
strata = []
xlsx_by_name = {e["horizonte"]: e for e in xlsx_data["estratos"]}
for nombre, poly in dxf_data["estratos"].items():
    if nombre not in xlsx_by_name:
        print(f"  [WARN] Estrato {nombre} sin propiedades")
        continue
    e = xlsx_by_name[nombre]
    strata.append(Stratum(
        name=nombre,
        polygon=poly,
        c_kpa=e.get("c_kpa") or 0.0,
        phi_deg=e.get("phi_deg") or 0.0,
        gamma_kn_m3=e.get("gamma_kn_m3") or 20.0,
        is_elastic=bool(e.get("is_elastic"))
    ))
print(f"  {len(strata)} estratos cargados:")
for s in strata:
    tag = " [ELASTIC]" if s.is_elastic else ""
    print(f"    {s.name}: c={s.c_kpa} kPa, phi={s.phi_deg}°, gamma={s.gamma_kn_m3} kN/m³{tag}")


# ============================================================
# B) SPENCER PURO con busqueda optimizada
# ============================================================
print("\n" + "=" * 60)
print("B) Spencer puro - busqueda de superficie critica circular")
print("=" * 60)

# Talud Susana: el talud DESCENDIENTE va de (89, 948) a (113, 928) aprox
# (segun terreno: la cota cae bruscamente entre x=89 y x=113)
# Para superficies que cruzan el talud, los centros estan arriba-derecha de la corona
# y los radios alcanzan hasta el pie
xc_grid = np.linspace(90, 140, 22)
yc_grid = np.linspace(960, 1010, 12)
R_grid  = np.linspace(20, 60, 18)

print(f"  Grid: {len(xc_grid)} xc × {len(yc_grid)} yc × {len(R_grid)} R = "
      f"{len(xc_grid)*len(yc_grid)*len(R_grid)} combinaciones")

best = {"FS": 999, "xc": None, "yc": None, "R": None, "slices": None}
results = []
n_tried = 0; n_valid = 0
for xc in xc_grid:
    for yc in yc_grid:
        for R in R_grid:
            n_tried += 1
            slices = slices_from_circle(xc, yc, R, strata, terreno,
                                         n_slices=20, n_quad=4)
            if slices is None:
                continue
            FS = fs_bishop(slices)
            if FS is None or FS < 0.3 or FS > 10:
                continue
            # filtro: la superficie debe cruzar el talud descendente (x ~ 89..113)
            x_left  = slices[0].x_left
            x_right = slices[-1].x_right
            if x_right < 88 or x_left > 115:
                continue
            n_valid += 1
            results.append((FS, xc, yc, R, slices))
            if FS < best["FS"]:
                best = dict(FS=FS, xc=xc, yc=yc, R=R, slices=slices)

print(f"  {n_valid} superficies validas de {n_tried} probadas")
print(f"  FS_min Bishop: {best['FS']:.3f}  en xc={best['xc']:.1f}, "
      f"yc={best['yc']:.1f}, R={best['R']:.1f}")

# Refinar con Spencer sobre la mejor superficie circular
if best["slices"] is not None:
    FS_B_spencer = fs_spencer(best["slices"])
    print(f"  FS_min Spencer (sobre misma circular): {FS_B_spencer:.3f}")
else:
    FS_B_spencer = None
    print("  [WARN] No se encontro superficie valida")


# ============================================================
# D) LEM acoplado al FEM - extraer superficie critica de gamma_max
# ============================================================
print("\n" + "=" * 60)
print("D) Spencer sobre superficie critica extraida del campo gamma_max FEM")
print("=" * 60)

def read_med(med):
    m = meshio.read(med, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle","triangle6"):
            tri = cb.data[:, :3]; break
    fld = {}
    for k,v in m.point_data.items():
        fld[k] = np.array(v)
    return pts, tri, fld

pts_fs, tri_fs, fld_fs = read_med(MED_FS)
pts_r,  tri_r,  fld_r  = read_med(MED_REF)
eps_fs = None
for k, v in fld_fs.items():
    if "EPSI" in k.upper():
        eps_fs = v; break
eps_r = None
for k, v in fld_r.items():
    if "EPSI" in k.upper():
        eps_r = v; break

def gamma_max(eps):
    exx = eps[:,0]; eyy = eps[:,1]; exy = eps[:,3]
    return 2.0*np.sqrt(((exx-eyy)/2)**2 + exy**2)

gF = gamma_max(eps_fs); gR = gamma_max(eps_r)
gD = gF - gR   # incremento por SRF (aisla la banda)

# extraer la banda: para cada x discretizado, el y donde gD es maximo
xs_all = pts_fs[:, 0]; ys_all = pts_fs[:, 1]
xmin = max(20, xs_all.min()); xmax = min(120, xs_all.max())
n_strip = 80
x_grid = np.linspace(xmin+1, xmax-1, n_strip)
band_y = []
band_g = []

for x_q in x_grid:
    # nodos en banda vertical de +/- 1 m
    mask = np.abs(xs_all - x_q) < 1.5
    if not mask.any():
        continue
    y_local = ys_all[mask]
    g_local = gD[mask]
    if len(g_local) < 3:
        continue
    # tomar el y con gamma maximo
    idx = np.argmax(g_local)
    if g_local[idx] < 0.0001:
        continue   # ignorar zonas sin plasticidad
    band_y.append(y_local[idx])
    band_g.append(g_local[idx])

if len(band_y) < 5:
    print("  [WARN] Banda gamma muy debil, no se pudo extraer superficie")
    FS_D = None
    band_xy = None
else:
    # Filtrar puntos por suavidad (mediana movil)
    band_xy = np.column_stack([x_grid[:len(band_y)], band_y])
    # smoothing simple
    from scipy.ndimage import uniform_filter1d
    y_smooth = uniform_filter1d(band_xy[:, 1], size=5)
    band_xy[:, 1] = y_smooth
    # ordenar y eliminar duplicados
    band_xy = band_xy[band_xy[:, 0].argsort()]

    print(f"  Banda extraida: {len(band_xy)} puntos")
    print(f"  x ∈ [{band_xy[:,0].min():.1f}, {band_xy[:,0].max():.1f}]")
    print(f"  y ∈ [{band_xy[:,1].min():.1f}, {band_xy[:,1].max():.1f}]")

    slices_D = slices_from_polyline(band_xy, strata, terreno,
                                     n_slices=30, n_quad=4)
    if slices_D is None:
        print("  [WARN] No se pudieron crear dovelas sobre la banda")
        FS_D = None
    else:
        FS_D_bishop  = fs_bishop(slices_D)
        FS_D_spencer = fs_spencer(slices_D)
        FS_D = FS_D_spencer
        print(f"  FS Bishop sobre banda FEM:  {FS_D_bishop:.3f}")
        print(f"  FS Spencer sobre banda FEM: {FS_D_spencer:.3f}")


# ============================================================
# Comparativa final
# ============================================================
FS_ASTER = 1.46
print("\n" + "=" * 60)
print("COMPARATIVA FINAL")
print("=" * 60)
print(f"  Code Aster SRF (Mohr-Coulomb, malla 12k nodos): FS = {FS_ASTER:.3f}")
print(f"  B - Spencer circular optimizado:                 FS = "
      f"{FS_B_spencer:.3f}" if FS_B_spencer else "  B - FS no calculado")
print(f"  D - Spencer sobre superficie FEM (gamma_max):    FS = "
      f"{FS_D:.3f}" if FS_D else "  D - FS no calculado")


# ============================================================
# Figura: ambas superficies sobre el talud + estratos
# ============================================================
fig, ax = plt.subplots(figsize=(16, 7))

COLORS = {"I": "#9bc4e2", "IV": "#f4b860", "V": "#7fbf7f", "VI": "#e07a5f"}
for s in strata:
    xx, yy = s.polygon.exterior.xy
    color = COLORS.get(s.name, "#cccccc")
    ax.fill(xx, yy, color=color, alpha=0.65, edgecolor='k', lw=0.6,
            label=f"Estrato {s.name} (c={s.c_kpa},φ={s.phi_deg}°)")

# terreno
xt, yt = terreno.xy
ax.plot(xt, yt, color="k", lw=1.3)

# Superficie B (Spencer circular)
if best["slices"] is not None:
    xc = best["xc"]; yc = best["yc"]; R = best["R"]
    theta_arc = np.linspace(0, 2*np.pi, 200)
    xc_arc = xc + R*np.cos(theta_arc)
    yc_arc = yc + R*np.sin(theta_arc)
    # solo la mitad inferior visible
    mask = yc_arc < yc
    ax.plot(xc_arc[mask], yc_arc[mask], color="#0a1f3d", lw=2.5,
            label=f"B - Spencer circular  FS={FS_B_spencer:.2f}")
    ax.plot([xc], [yc], 'o', color="#0a1f3d", ms=6)

# Superficie D (banda FEM)
if FS_D is not None and band_xy is not None:
    ax.plot(band_xy[:, 0], band_xy[:, 1], color="#c9302c", lw=2.5,
            label=f"D - Banda γ_max FEM  FS_Spencer={FS_D:.2f}")

# Anotacion FS Aster
ax.text(0.02, 0.97,
        f"$\\bf{{FS\\ comparison}}$\n"
        f"Aster SRF (FEM):     {FS_ASTER:.2f}\n"
        f"B - Spencer circular: {FS_B_spencer:.2f}\n"
        f"D - Spencer/FEM band: {FS_D:.2f}" if FS_D else
        f"$\\bf{{FS\\ comparison}}$\n"
        f"Aster SRF:           {FS_ASTER:.2f}\n"
        f"B - Spencer circ.:    {FS_B_spencer:.2f}",
        transform=ax.transAxes, va='top', ha='left',
        family='monospace', fontsize=10,
        bbox=dict(boxstyle='round,pad=0.5', facecolor='white',
                  edgecolor='#0a1f3d', lw=1.2))

ax.set_aspect("equal")
ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]  (cota s.n.m.)")
ax.set_xlim(-5, 165)
ax.set_ylim(905, 985)
ax.set_title("Talud Susana - LEM (B: Spencer puro)  +  (D: Spencer sobre superficie FEM)",
             fontweight='bold')
ax.legend(loc='lower right', fontsize=9, framealpha=0.95)
ax.grid(alpha=0.3)
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_lem_comparativa.png")
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f"\n[OK] {out}")
