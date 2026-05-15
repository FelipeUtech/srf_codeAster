"""
Plot post-proceso individual de una estrategia.

Lee el .rmed final, extrae el ultimo estado y genera fig con:
  - contornos |u|
  - malla deformada visible con triplot
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio

if len(sys.argv) < 2:
    print("Uso: plot_estrategia.py archivo.rmed [--out=fig.png] [--name=Estrategia] [--ref=ref.rmed]")
    sys.exit(1)
MED = sys.argv[1]
OUT = MED.replace(".rmed", "_deformada.png")
NAME = "Estrategia"
REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
for a in sys.argv[2:]:
    if a.startswith("--out="): OUT = a.split("=",1)[1]
    elif a.startswith("--name="): NAME = a.split("=",1)[1]
    elif a.startswith("--ref="): REF = a.split("=",1)[1]

if not os.path.exists(MED):
    print(f"[ERROR] {MED} no existe")
    sys.exit(1)

m = meshio.read(MED, file_format="med")
pts = m.points[:, :2]
tri = None
for cb in m.cells:
    if cb.type in ("triangle","triangle6"):
        tri = cb.data[:, :3]; break

# En Aster multi-instant, meshio crea N keys: "resu____DEPL[0] - 0", "[1] - 0.03", ...
# Buscamos el de tiempo mas alto
depl_keys = [k for k in m.point_data.keys() if "DEPL" in k.upper()]
if not depl_keys:
    print("[ERROR] No DEPL")
    sys.exit(1)

# Extraer tiempo de cada key
def time_of_key(k):
    if " - " in k:
        try:
            return float(k.split(" - ")[1])
        except: return -1
    return -1

depl_keys_sorted = sorted(depl_keys, key=time_of_key)
last_key = depl_keys_sorted[-1]
disp = np.array(m.point_data[last_key])
t_last = time_of_key(last_key)
print(f"Tomando ultimo paso: {last_key}  (t={t_last})")
print(f"disp shape: {disp.shape}")
if disp.ndim == 3:
    disp = disp[:, :, -1]

ux, uy = disp[:, 0], disp[:, 1]
umag = np.sqrt(ux**2 + uy**2)
print(f"|u| TOTAL max = {umag.max()*1000:.1f} mm  (uy min = {uy.min()*1000:.1f} mm)")

# Restar referencia F=1.0 (gravedad solo, material original) para aislar Δu por SRF
ux_rel, uy_rel = ux, uy
ref_loaded = False
if REF and os.path.exists(REF):
    try:
        mr = meshio.read(REF, file_format="med")
        d_ref = None
        for k, v in mr.point_data.items():
            if "DEPL" in k.upper():
                arr = np.array(v)
                if arr.ndim == 2 and arr.shape == disp.shape:
                    d_ref = arr; break
        if d_ref is not None:
            ux_rel = ux - d_ref[:, 0]
            uy_rel = uy - d_ref[:, 1]
            ref_loaded = True
            print(f"[OK] Restada referencia F=1.0 desde {os.path.basename(REF)}")
    except Exception as e:
        print(f"[WARN] No se pudo restar ref: {e}")

umag_rel = np.sqrt(ux_rel**2 + uy_rel**2)
print(f"Δ|u| (relativo F=1.0) max = {umag_rel.max()*1000:.1f} mm")

# Usar Δu como cantidad principal a graficar
ux = ux_rel; uy = uy_rel; umag = umag_rel

# Contorno externo
def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0) + 1
    return [(a,b) for (a,b),c in edges.items() if c==1]
ext = boundary(pts, tri)

# Escala automatica
bbox = (pts[:,0].max()-pts[:,0].min(), pts[:,1].max()-pts[:,1].min())
target = 0.10 * min(bbox)
scale = max(1.0, target / max(umag.max(), 1e-9))
pts_def = pts.copy()
pts_def[:,0] += scale * ux
pts_def[:,1] += scale * uy

# Figura 2 paneles: |u| color  +  malla deformada
fig, axes = plt.subplots(1, 2, figsize=(18, 6.5))

# Panel 1: Δu relativo F=1.0
ax = axes[0]
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umag*1000,
                  shading='gouraud', cmap='turbo')
for a, b in ext:
    ax.plot([pts[a,0], pts[b,0]], [pts[a,1], pts[b,1]],
            color='black', lw=0.6, alpha=0.7)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('Δ|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"Δ|u| = u - u(F=1.0)  max = {umag.max()*1000:.1f} mm",
             fontweight='bold')

# Panel 2: malla deformada amplificada
ax = axes[1]
ax.triplot(pts[:,0], pts[:,1], tri, color='lightgray', lw=0.25, alpha=0.6)
for a, b in ext:
    ax.plot([pts[a,0], pts[b,0]], [pts[a,1], pts[b,1]],
            color='#777777', lw=1.2, alpha=0.5, ls='--')
tc2 = ax.tripcolor(pts_def[:,0], pts_def[:,1], tri, umag*1000,
                   shading='gouraud', cmap='Reds')
ax.triplot(pts_def[:,0], pts_def[:,1], tri, color='black', lw=0.25, alpha=0.65)
for a, b in ext:
    ax.plot([pts_def[a,0], pts_def[b,0]],
            [pts_def[a,1], pts_def[b,1]],
            color='#400000', lw=1.4)
plt.colorbar(tc2, ax=ax, shrink=0.85).set_label('Δ|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"Malla deformada x{scale:.0f}  (relativo a F=1.0)",
             fontweight='bold')

# margenes
xmin, xmax = pts[:,0].min(), pts[:,0].max()
ymin, ymax = pts[:,1].min(), pts[:,1].max()
mx = 0.04*(xmax-xmin); my = 0.10*(ymax-ymin)
for ax in axes:
    ax.set_xlim(xmin-mx, xmax+mx)
    ax.set_ylim(ymin-my, ymax+my)
    ax.grid(alpha=0.2)

fig.suptitle(NAME, fontsize=13, fontweight='bold')
fig.tight_layout()
fig.savefig(OUT, dpi=140, bbox_inches='tight')
print(f"[OK] {OUT}")
