"""
4 figuras formato benchmark Slide2 adaptadas al caso SUSANA:

  1) fig_curva_FS_susana.png    - curva F vs u_max
  2) fig_dashboard_susana_4p.png - 2x2: |u|ref, |u|FS, Delta_u, gamma_max
  3) fig_malla_deformada_susana.png - malla deformada con triplot encima
  4) fig_vectores_susana.png    - vectores de desplazamiento

Usa:
  REF = susana_elastico.rmed  (F=1.0 gravedad sobre material original)
  FS  = s5_indl.rmed          (F=1.46 FS con outputs ricos)
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch
import meshio
from scipy.interpolate import LinearNDInterpolator

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
MED_REF = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"
MED_FS  = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s5_indl.rmed"
RESULTS_TXT = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/srf_results.txt"
FS_VAL = 1.46

# Paleta RS2
cm_rs2 = LinearSegmentedColormap.from_list('rs2', [
    (0.00, '#1a1aa0'), (0.10, '#0040ff'), (0.25, '#00aaff'),
    (0.40, '#00ffaa'), (0.55, '#80ff00'), (0.70, '#ffff00'),
    (0.82, '#ff8000'), (0.92, '#ff2000'), (1.00, '#800000')
], N=256)


# ============================================================
# Helpers
# ============================================================
def read_med_data(path):
    m = meshio.read(path, file_format="med")
    pts = m.points[:, :2]
    tri = None
    for cb in m.cells:
        if cb.type in ("triangle","triangle6"):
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

def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0) + 1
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

def draw_outline(ax, ext, pts, color='black', lw=0.8, alpha=0.7):
    for a, b in ext:
        ax.plot([pts[a,0], pts[b,0]], [pts[a,1], pts[b,1]],
                color=color, lw=lw, alpha=alpha)

# ============================================================
# Cargar datos
# ============================================================
print("Leyendo referencia (F=1.0)...")
pts_r, tri_r, m_r = read_med_data(MED_REF)
dispR = get_last(m_r, "DEPL")
epsR  = get_last(m_r, "EPSI")

print("Leyendo FS (F=1.46)...")
pts, tri, m_f = read_med_data(MED_FS)
dispF = get_last(m_f, "DEPL")
epsF  = get_last(m_f, "EPSI")

if dispR.shape != dispF.shape:
    print(f"WARN: shapes diferentes ref={dispR.shape} fs={dispF.shape}")

uxR, uyR = dispR[:,0], dispR[:,1]
uxF, uyF = dispF[:,0], dispF[:,1]
umR = np.sqrt(uxR**2 + uyR**2)
umF = np.sqrt(uxF**2 + uyF**2)
dux = uxF - uxR; duy = uyF - uyR
umD = np.sqrt(dux**2 + duy**2)

def gamma_max(eps):
    exx = eps[:,0]; eyy = eps[:,1]; exy = eps[:,3]
    return 2.0*np.sqrt(((exx-eyy)/2)**2 + exy**2)

gR = gamma_max(epsR)
gF = gamma_max(epsF)
gD = np.maximum(gF - gR, 0.0)   # Delta gamma SIEMPRE relativo a F=1.0

# Solo el panel "F=1.0" muestra gravedad absoluta. Los otros 3 son SIEMPRE relativos.
# Esto sigue la regla: graficar Δvariable respecto al estado de gravedad (F=1.0)
umF_rel = umD            # |u| en FS -> usamos Δ|u| (relativo)
gF_rel  = gD             # γ_max en FS -> usamos Δγ_max (relativo)

print(f"|u| F=1.0    max = {umR.max()*1000:.1f} mm  (REFERENCIA absoluta)")
print(f"Δ|u| SRF     max = {umD.max()*1000:.1f} mm  (relativo a F=1.0)")
print(f"γ F=1.0      max = {gR.max()*100:.3f}%")
print(f"γ F=FS       max = {gF.max()*100:.3f}%  (absoluto)")
print(f"Δγ_max SRF   max = {gD.max()*100:.3f}%  (relativo a F=1.0)")

ext = boundary(pts, tri)
poly_xy = domain_polygon(ext, pts)


# ============================================================
# FIGURA 1: Curva FS (ya existe; copio adaptada)
# ============================================================
def plot_curva():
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
    F_div = F_arr[ok_arr==0].min() if (ok_arr==0).any() else None
    FS = F_ok.max()

    fig, ax = plt.subplots(figsize=(11, 6.5))
    ax.plot(F_ok, u_ok, 'o-', color='#0a1f3d', lw=2.4, ms=9, label='Convergido')
    if F_div is not None:
        ax.axvline(F_div, color='#c9302c', ls='--', lw=2,
                   label=f'Divergencia F={F_div:.2f}')
    ax.axvline(FS, color='#d4af37', ls=':', lw=2.8, label=f'FS = {FS:.3f}')
    ax.set_xlabel('Factor de reducción F', fontsize=12)
    ax.set_ylabel('u_max [mm]', fontsize=12)
    ax.set_title(f"Talud Susana - SRF Code Aster (Mohr-Coulomb, malla 12k nodos)\n"
                 f"FS = {FS:.3f}",
                 fontsize=12, fontweight='bold')
    ax.grid(alpha=0.35)
    ax.legend(loc='upper left', fontsize=11)
    fig.tight_layout()
    out = os.path.join(OUT_DIR, "fig_curva_FS_susana.png")
    fig.savefig(out, dpi=150, bbox_inches='tight')
    print(f"[OK] {out}")

plot_curva()


# ============================================================
# FIGURA 2: Dashboard 2x2 - |u|ref, |u|FS, Delta_u, gamma_max
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(18, 10))

def plot_field(ax, field, title, cmap, units='mm', vmax_clip=0.95):
    vmin = 0
    if vmax_clip < 1:
        vmax = np.percentile(field, vmax_clip*100)
    else:
        vmax = field.max()
    if vmax <= 0: vmax = 1e-6
    tc = ax.tripcolor(pts[:,0], pts[:,1], tri, field,
                      shading='gouraud', cmap=cmap, vmin=vmin, vmax=vmax)
    draw_outline(ax, ext, pts)
    plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label(units)
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
    ax.set_title(title, fontweight='bold', fontsize=11)
    ax.grid(alpha=0.2)
    return tc

# REGLA: TODAS las variables se grafican relativas a F=1.0 (gravedad restada)
# Solo el panel (0,0) muestra el estado absoluto F=1.0 (gravedad pura) como referencia

# 1) |u| F=1.0 (referencia absoluta - gravedad pura, NO se le resta nada)
plot_field(axes[0,0], umR*1000,
           f"|u| bajo gravedad (F=1.0, REFERENCIA)\nmax = {umR.max()*1000:.1f} mm",
           cmap='Blues', units='[mm]', vmax_clip=1.0)

# 2) Δ|u| en F=FS = u(FS) - u(F=1.0)  - SRF aislado
plot_field(axes[0,1], umD*1000,
           f"Δ|u| en F=FS  = u(F={FS_VAL:.2f}) - u(F=1.0)\n"
           f"max = {umD.max()*1000:.1f} mm  --  desplazamiento por SRF (gravedad restada)",
           cmap='Reds', units='[mm]', vmax_clip=1.0)

# 3) γ_max F=1.0 (referencia de cizalla bajo gravedad)
plot_field(axes[1,0], gR*100,
           f"γ$_{{max}}$ bajo gravedad (F=1.0, REFERENCIA)\n"
           f"max = {gR.max()*100:.3f}%  --  cizalla elastica gravitatoria",
           cmap=cm_rs2, units='[%]', vmax_clip=0.95)

# 4) Δγ_max en F=FS = γ(FS) - γ(F=1.0)  - banda aislada
plot_field(axes[1,1], gD*100,
           f"Δγ$_{{max}}$ = γ(F={FS_VAL:.2f}) - γ(F=1.0)\n"
           f"max = {gD.max()*100:.3f}%  --  BANDA DE CIZALLA AISLADA (gravedad restada)",
           cmap=cm_rs2, units='[%]', vmax_clip=0.95)

fig.suptitle(f"Talud Susana CEMEX - SRF Code Aster (Mohr-Coulomb)  |  FS = {FS_VAL:.2f}",
             fontsize=14, fontweight='bold', y=1.00)
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_dashboard_susana_4p.png")
fig.savefig(out, dpi=140, bbox_inches='tight')
print(f"[OK] {out}")


# ============================================================
# FIGURA 3: Malla deformada (malla original + malla deformada con triplot)
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(20, 7))

# (a) F=1.0: gravedad
sc1 = 30.0
pts_d1 = pts.copy()
pts_d1[:,0] += sc1 * uxR
pts_d1[:,1] += sc1 * uyR
ax = axes[0]
ax.triplot(pts[:,0], pts[:,1], tri, color='#cccccc', lw=0.25, alpha=0.7)
draw_outline(ax, ext, pts, color='gray', lw=1.0, alpha=0.6)
tc = ax.tripcolor(pts_d1[:,0], pts_d1[:,1], tri, umR*1000,
                  shading='gouraud', cmap='Blues')
ax.triplot(pts_d1[:,0], pts_d1[:,1], tri, color='black', lw=0.25, alpha=0.6)
plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"F = 1.0 (referencia gravedad)\n"
             f"Malla deformada ×{sc1:.0f}  --  |u|max = {umR.max()*1000:.1f} mm",
             fontweight='bold')

# (b) Δu por SRF (relativo F=1.0)  -- gravedad restada
sc2 = 200.0    # Δu es pequeno (25 mm) -> amplificacion mayor
pts_d2 = pts.copy()
pts_d2[:,0] += sc2 * dux
pts_d2[:,1] += sc2 * duy
ax = axes[1]
ax.triplot(pts[:,0], pts[:,1], tri, color='#cccccc', lw=0.25, alpha=0.7)
draw_outline(ax, ext, pts, color='gray', lw=1.0, alpha=0.6)
tc = ax.tripcolor(pts_d2[:,0], pts_d2[:,1], tri, umD*1000,
                  shading='gouraud', cmap='Reds')
ax.triplot(pts_d2[:,0], pts_d2[:,1], tri, color='black', lw=0.25, alpha=0.6)
plt.colorbar(tc, ax=ax, shrink=0.85, pad=0.02).set_label('Δ|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"Δu = u(F=FS={FS_VAL:.2f}) - u(F=1.0)  --  GRAVEDAD RESTADA\n"
             f"Malla deformada ×{sc2:.0f}  --  Δ|u|max = {umD.max()*1000:.1f} mm  --  MECANISMO DE FALLA",
             fontweight='bold')

fig.suptitle("Talud Susana - Malla deformada (Code Aster SRF, MC asociado, malla 12.160 nodos)",
             fontsize=13, fontweight='bold')
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_malla_deformada_susana.png")
fig.savefig(out, dpi=140, bbox_inches='tight')
print(f"[OK] {out}")


# ============================================================
# FIGURA 4: Vectores
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(20, 7))

def subsample_grid(pts_, ux_, uy_, umag_, nx=35, ny=12):
    xmin = pts_[:,0].min(); xmax = pts_[:,0].max()
    ymin = pts_[:,1].min(); ymax = pts_[:,1].max()
    fx = LinearNDInterpolator(pts_, ux_, fill_value=0.0)
    fy = LinearNDInterpolator(pts_, uy_, fill_value=0.0)
    fm = LinearNDInterpolator(pts_, umag_, fill_value=0.0)
    xs = np.linspace(xmin+2, xmax-2, nx)
    ys = np.linspace(ymin+2, ymax-2, ny)
    XX, YY = np.meshgrid(xs, ys)
    UX = fx(XX, YY); UY = fy(XX, YY); UM = fm(XX, YY)
    if poly_xy is not None:
        path = MplPath(poly_xy)
        inside = path.contains_points(
            np.column_stack([XX.ravel(), YY.ravel()])).reshape(XX.shape)
        UX = np.where(inside, UX, np.nan)
        UY = np.where(inside, UY, np.nan)
        UM = np.where(inside, UM, np.nan)
    return XX, YY, UX, UY, UM

# (a) F=1.0
ax = axes[0]
draw_outline(ax, ext, pts, color='#702070', lw=2.0)
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umR*1000,
                  shading='gouraud', cmap='Blues', alpha=0.35)
patch = PathPatch(MplPath(poly_xy), transform=ax.transData, fc='none', ec='none')
ax.add_patch(patch); tc.set_clip_path(patch)
XX, YY, UX, UY, UM = subsample_grid(pts, uxR, uyR, umR)
q = ax.quiver(XX, YY, UX, UY, UM*1000, cmap='Blues',
              scale=0.35, width=0.0015, headwidth=3.5, headlength=4,
              headaxislength=3.5, edgecolor='k', linewidth=0.15)
plt.colorbar(q, ax=ax, shrink=0.85).set_label('|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"F = 1.0 (referencia gravedad)\n"
             f"Vectores de desplazamiento  --  |u|max = {umR.max()*1000:.1f} mm",
             fontweight='bold')

# (b) Δu = u(FS) - u(F=1.0)  --- VECTORES DEL INCREMENTO POR SRF (gravedad restada)
ax = axes[1]
draw_outline(ax, ext, pts, color='#702070', lw=2.0)
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, umD*1000,
                  shading='gouraud', cmap='Reds', alpha=0.35)
patch = PathPatch(MplPath(poly_xy), transform=ax.transData, fc='none', ec='none')
ax.add_patch(patch); tc.set_clip_path(patch)
XX, YY, UX, UY, UM = subsample_grid(pts, dux, duy, umD)
q = ax.quiver(XX, YY, UX, UY, UM*1000, cmap='Reds',
              scale=0.10, width=0.0015, headwidth=3.5, headlength=4,
              headaxislength=3.5, edgecolor='k', linewidth=0.15)
plt.colorbar(q, ax=ax, shrink=0.85).set_label('Δ|u| [mm]')
ax.set_aspect('equal')
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
ax.set_title(f"Δu por SRF = u(F={FS_VAL:.2f}) - u(F=1.0)  --  GRAVEDAD RESTADA\n"
             f"Vectores del mecanismo de falla  --  Δ|u|max = {umD.max()*1000:.1f} mm",
             fontweight='bold')

fig.suptitle("Talud Susana - Vectores de desplazamiento (Code Aster SRF)",
             fontsize=13, fontweight='bold')
fig.tight_layout()
out = os.path.join(OUT_DIR, "fig_vectores_susana.png")
fig.savefig(out, dpi=140, bbox_inches='tight')
print(f"[OK] {out}")
