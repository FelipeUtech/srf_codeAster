"""Dashboard SRF: F=ref + F=FS -> |u|, Δu, γ_max, deformada + vectores."""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import meshio

if len(sys.argv) < 3:
    print("Uso: plot_dashboard_srf.py REF.rmed FS.rmed [--out=dashboard.png] [--fs=1.46]")
    sys.exit(1)
MED_REF = sys.argv[1]
MED_FS  = sys.argv[2]
OUT = "dashboard_srf.png"
FS_VAL = 1.46
for a in sys.argv[3:]:
    if a.startswith("--out="): OUT = a.split("=",1)[1]
    elif a.startswith("--fs="): FS_VAL = float(a.split("=",1)[1])

def read(med):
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

def pick(fld, key):
    for k,v in fld.items():
        if key in k.upper(): return v
    return None

print(f"Lectura REF: {MED_REF}")
pts, tri, fr = read(MED_REF)
print(f"Lectura FS : {MED_FS}")
pts2, tri2, ff = read(MED_FS)

dR = pick(fr, "DEPL"); dF = pick(ff, "DEPL")
eR = pick(fr, "EPSI"); eF = pick(ff, "EPSI")

uxR, uyR = dR[:,0], dR[:,1]
uxF, uyF = dF[:,0], dF[:,1]
umR = np.sqrt(uxR**2 + uyR**2)
umF = np.sqrt(uxF**2 + uyF**2)
dux = uxF - uxR; duy = uyF - uyR
umD = np.sqrt(dux**2 + duy**2)

def gamma(eps):
    exx = eps[:,0]; eyy = eps[:,1]; exy = eps[:,3]
    return 2.0*np.sqrt(((exx-eyy)/2)**2 + exy**2)

gR = gamma(eR); gF = gamma(eF)
gD = gF - gR

print(f"|u| F=ref max = {umR.max()*1000:.1f} mm")
print(f"|u| F=FS  max = {umF.max()*1000:.1f} mm")
print(f"Δu        max = {umD.max()*1000:.1f} mm")
print(f"γ_max FS      = {gF.max():.4f}  ({gF.max()*100:.1f}%)")

# Contorno externo
def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a,b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0)+1
    return [(a,b) for (a,b),c in edges.items() if c==1]
ext = boundary(pts, tri)

# Colormap RS2/Plaxis
cm_rs2 = LinearSegmentedColormap.from_list('rs2', [
    (0.0,'#1a1aa0'),(0.10,'#0040ff'),(0.25,'#00aaff'),(0.40,'#00ffaa'),
    (0.55,'#80ff00'),(0.70,'#ffff00'),(0.82,'#ff8000'),(0.92,'#ff2000'),
    (1.0,'#800000')], N=256)

def draw_outline(ax, ext, pts):
    for a,b in ext:
        ax.plot([pts[a,0],pts[b,0]],[pts[a,1],pts[b,1]],
                color='black', lw=0.6, alpha=0.7)

# ---------------- Dashboard 2x2 ----------------
fig, axes = plt.subplots(2, 2, figsize=(18, 9.5))

# 1) |u| F=ref
ax = axes[0,0]
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umR*1000,
                  shading='gouraud', cmap='Blues')
draw_outline(ax, ext, pts)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_title(f"|u| en F=0.5 (BASE referencia)\nmax = {umR.max()*1000:.1f} mm",
             fontweight='bold', fontsize=10)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# 2) |u| F=FS
ax = axes[0,1]
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umF*1000,
                  shading='gouraud', cmap='Reds')
draw_outline(ax, ext, pts)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_title(f"|u| en F=FS={FS_VAL:.2f} (resistencia reducida)\nmax = {umF.max()*1000:.1f} mm",
             fontweight='bold', fontsize=10)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# 3) Δu = u(FS) - u(ref)
ax = axes[1,0]
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umD*1000,
                  shading='gouraud', cmap='inferno_r')
draw_outline(ax, ext, pts)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('Δ|u| [mm]')
ax.set_aspect('equal')
ax.set_title(f"Δ|u| = u(F={FS_VAL:.2f}) - u(F=0.5)\n"
             f"max = {umD.max()*1000:.1f} mm  --  superficie de falla aislada",
             fontweight='bold', fontsize=10)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# 4) γ_max
ax = axes[1,1]
vmax = max(np.percentile(gF, 99), 1e-5)
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, gF,
                  shading='gouraud', cmap=cm_rs2, vmin=0, vmax=vmax)
draw_outline(ax, ext, pts)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('γ_max [-]')
ax.set_aspect('equal')
ax.set_title(f"Maximum Shear Strain $\\gamma_{{max}}$ en F=FS\n"
             f"max = {gF.max():.4f} ({gF.max()*100:.2f}%)  --  banda cortante",
             fontweight='bold', fontsize=10)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

fig.suptitle(f"Talud Susana CEMEX - SRF Code Aster (Mohr-Coulomb)  |  FS = {FS_VAL:.2f}",
             fontsize=13, fontweight='bold', y=1.0)
fig.tight_layout()
fig.savefig(OUT, dpi=140, bbox_inches='tight')
print(f"[OK] {OUT}")

# ---------------- Deformada + Vectores ----------------
OUT2 = OUT.replace(".png", "_deformada.png")
fig2, axes2 = plt.subplots(1, 2, figsize=(20, 7))

# (a) Vectores u en F=FS
ax = axes2[0]
draw_outline(ax, ext, pts)
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umF*1000,
                  shading='gouraud', cmap='Reds', alpha=0.4)
# Submuestrear con LinearNDInterpolator
from scipy.interpolate import LinearNDInterpolator
fxF = LinearNDInterpolator(pts, uxF, fill_value=0.0)
fyF = LinearNDInterpolator(pts, uyF, fill_value=0.0)
xmin, xmax = pts[:,0].min(), pts[:,0].max()
ymin, ymax = pts[:,1].min(), pts[:,1].max()
nx, ny = 35, 14
XX, YY = np.meshgrid(np.linspace(xmin+2, xmax-2, nx),
                     np.linspace(ymin+2, ymax-2, ny))
UX = fxF(XX, YY); UY = fyF(XX, YY); UM = np.sqrt(UX**2 + UY**2)
# Mascara con path del contorno
from matplotlib.path import Path as MplPath
adj = {}
for a,b in ext:
    adj.setdefault(a, []).append(b)
    adj.setdefault(b, []).append(a)
if adj:
    start = next(iter(adj))
    poly = [start]; prev=None; cur=start
    while True:
        nx_n = [n for n in adj[cur] if n != prev]
        if not nx_n: break
        nxt = nx_n[0]
        if nxt == start: break
        poly.append(nxt); prev=cur; cur=nxt
        if len(poly) > len(adj)+5: break
    path = MplPath(pts[poly])
    inside = path.contains_points(np.column_stack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
    UX = np.where(inside, UX, np.nan)
    UY = np.where(inside, UY, np.nan)
    UM = np.where(inside, UM*1000, np.nan)
q = ax.quiver(XX, YY, UX, UY, UM, cmap='Reds',
              scale=2.5, width=0.0018, headwidth=3.5, headlength=4,
              edgecolor='k', linewidth=0.2)
plt.colorbar(q, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_title(f"Vectores de desplazamiento en F=FS={FS_VAL:.2f}\n"
             f"|u|max = {umF.max()*1000:.1f} mm",
             fontweight='bold')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# (b) Malla deformada amplificada
ax = axes2[1]
# Escala apropiada: target = 8% del lado menor
bbox = (xmax-xmin, ymax-ymin)
target = 0.08 * min(bbox)
scale = target / max(umF.max(), 1e-6)
pts_def = pts.copy()
pts_def[:,0] += scale * uxF
pts_def[:,1] += scale * uyF
ax.triplot(pts[:,0], pts[:,1], tri, color='lightgray', lw=0.25, alpha=0.5)
draw_outline(ax, ext, pts)
tc = ax.tripcolor(pts_def[:,0], pts_def[:,1], tri, umF*1000,
                  shading='gouraud', cmap='Reds')
ax.triplot(pts_def[:,0], pts_def[:,1], tri, color='black', lw=0.25, alpha=0.6)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_title(f"Malla deformada en F=FS={FS_VAL:.2f}  (×{scale:.0f})\n"
             f"gris=original, color=deformada",
             fontweight='bold')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

fig2.suptitle(f"Talud Susana - SRF Code Aster - Mecanismo de falla incipiente",
              fontsize=13, fontweight='bold')
fig2.tight_layout()
fig2.savefig(OUT2, dpi=140, bbox_inches='tight')
print(f"[OK] {OUT2}")
