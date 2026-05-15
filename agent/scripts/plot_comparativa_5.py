"""
Comparativa de las 5 estrategias en un solo dashboard 3x2 + reporte MD.
"""
import sys, os, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import meshio

DIR = sys.argv[1] if len(sys.argv) > 1 else "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
REF_MED = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run/susana_elastico.rmed"

# Cargar referencia F=1.0 (gravedad sobre material original)
disp_ref = None
if os.path.exists(REF_MED):
    try:
        mr = meshio.read(REF_MED, file_format="med")
        for k, v in mr.point_data.items():
            if "DEPL" in k.upper():
                arr = np.array(v)
                if arr.ndim == 2:
                    disp_ref = arr; break
        if disp_ref is not None:
            print(f"[REF] {REF_MED}: |u|max = {np.sqrt(disp_ref[:,0]**2 + disp_ref[:,1]**2).max()*1000:.1f} mm")
    except Exception as e:
        print(f"[WARN] No se cargo ref: {e}")

STRATEGIES = [
    ("s1_rech_lineaire", "S1 - RECH_LINEAIRE\n(linea de busqueda Newton)"),
    ("s2_pilotage",      "S2 - PILOTAGE\n(control desplazamiento)"),
    ("s3_grot_gdep",     "S3 - GROT_GDEP\n(grandes deformaciones)"),
    ("s4_dyna_relax",    "S4 - DYNA_NON_LINE\n(dinamica + damping Rayleigh)"),
    ("s5_baseline_long", "S5 - BASELINE estatico\n(sub-particion agresiva)"),
]

def read_med_or_none(path):
    if not os.path.exists(path):
        return None
    try:
        m = meshio.read(path, file_format="med")
        return m
    except Exception as e:
        print(f"[ERR] {path}: {e}")
        return None

def get_disp(m):
    # Multi-instant: claves "resu____DEPL[i] - tiempo"
    depl_keys = [k for k in m.point_data.keys() if "DEPL" in k.upper()]
    if not depl_keys:
        return None
    def t_of(k):
        if " - " in k:
            try: return float(k.split(" - ")[1])
            except: return -1
        return -1
    last = sorted(depl_keys, key=t_of)[-1]
    v = np.array(m.point_data[last])
    if v.ndim == 3:
        v = v[:, :, -1]
    return v

def get_tri(m):
    for cb in m.cells:
        if cb.type in ("triangle","triangle6"):
            return cb.data[:, :3]
    return None

def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0)+1
    return [(a,b) for (a,b),c in edges.items() if c==1]

# Cargar todos
results = {}
for key, title in STRATEGIES:
    med = os.path.join(DIR, f"{key}.rmed")
    m = read_med_or_none(med)
    if m is None:
        results[key] = None
        print(f"  [-] {key}: SIN .rmed")
        continue
    disp = get_disp(m)
    tri = get_tri(m)
    pts = m.points[:, :2]
    if disp is None or tri is None:
        results[key] = None
        print(f"  [-] {key}: sin DEPL/tri")
        continue
    ux, uy = disp[:,0], disp[:,1]
    # Restar referencia F=1.0 si disponible y dimensiones coinciden
    if disp_ref is not None and disp_ref.shape == disp.shape:
        ux = ux - disp_ref[:, 0]
        uy = uy - disp_ref[:, 1]
        rel_tag = "  (Δu rel F=1.0)"
    else:
        rel_tag = "  (absoluto)"
    um = np.sqrt(ux**2 + uy**2)
    results[key] = dict(pts=pts, tri=tri, ux=ux, uy=uy, umag=um,
                         u_max_mm=um.max()*1000, title=title,
                         ext=boundary(pts, tri))
    print(f"  [+] {key}: Δ|u|max = {um.max()*1000:.1f} mm{rel_tag}")

# ============================================================
# Dashboard 3x2 con las 5 estrategias + barra comparativa
# ============================================================
fig = plt.figure(figsize=(20, 13))
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.8], hspace=0.35, wspace=0.15)

axes_strat = [fig.add_subplot(gs[i//2, i%2]) for i in range(5)]
ax_bar = fig.add_subplot(gs[2, :])

valid_umax = []
for ax, (key, _) in zip(axes_strat, STRATEGIES):
    r = results[key]
    if r is None:
        ax.text(0.5, 0.5, f"{key}\nNO CONVERGIO",
                ha='center', va='center', fontsize=14, color='red',
                transform=ax.transAxes)
        ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_edgecolor('red'); spine.set_lw(2)
        continue
    pts = r['pts']; tri = r['tri']; um = r['umag']
    ux = r['ux']; uy = r['uy']
    # Escala automatica para deformada visible
    bbox = (pts[:,0].max()-pts[:,0].min(), pts[:,1].max()-pts[:,1].min())
    target = 0.10 * min(bbox)
    scale = max(1.0, target / max(um.max(), 1e-9))
    pts_def = pts.copy()
    pts_def[:,0] += scale * ux
    pts_def[:,1] += scale * uy
    # malla original
    ax.triplot(pts[:,0], pts[:,1], tri, color='lightgray', lw=0.2, alpha=0.5)
    # malla deformada
    tc = ax.tripcolor(pts_def[:,0], pts_def[:,1], tri, um*1000,
                      shading='gouraud', cmap='Reds')
    ax.triplot(pts_def[:,0], pts_def[:,1], tri, color='black', lw=0.2, alpha=0.55)
    # contornos
    for a, b in r['ext']:
        ax.plot([pts[a,0], pts[b,0]], [pts[a,1], pts[b,1]],
                color='#888888', lw=0.8, alpha=0.4, ls='--')
        ax.plot([pts_def[a,0], pts_def[b,0]],
                [pts_def[a,1], pts_def[b,1]],
                color='#400000', lw=1.2)
    plt.colorbar(tc, ax=ax, shrink=0.75, pad=0.02).set_label('Δ|u| [mm]')
    ax.set_aspect('equal')
    ax.set_xlabel('x [m]', fontsize=9); ax.set_ylabel('y [m]', fontsize=9)
    ax.set_title(f"{r['title']}\nΔ|u|max = {r['u_max_mm']:.1f} mm  (x{scale:.0f})",
                 fontsize=10, fontweight='bold')
    ax.grid(alpha=0.2)
    valid_umax.append((key, r['u_max_mm']))

# Comparativa
labels = []; umax_vals = []; colors = []
for key, title in STRATEGIES:
    r = results[key]
    labels.append(key.upper().replace('_', '\n').replace('S1\n', 'S1 ').replace('S2\n', 'S2 ').replace('S3\n', 'S3 ').replace('S4\n', 'S4 ').replace('S5\n', 'S5 '))
    if r is None:
        umax_vals.append(0)
        colors.append('#888888')
    else:
        umax_vals.append(r['u_max_mm'])
        colors.append('#0a1f3d')

bars = ax_bar.bar(labels, umax_vals, color=colors, alpha=0.85, edgecolor='black', lw=0.8)
ax_bar.set_ylabel('Δ|u|max [mm]  (relativo a F=1.0)', fontsize=11)
ax_bar.set_title('Comparativa: Δu por SRF aislado de la gravedad elástica',
                 fontsize=12, fontweight='bold')
ax_bar.grid(alpha=0.3, axis='y')
for bar, v in zip(bars, umax_vals):
    if v > 0:
        ax_bar.text(bar.get_x() + bar.get_width()/2, v + 5,
                    f'{v:.1f}', ha='center', fontsize=11, fontweight='bold')
    else:
        ax_bar.text(bar.get_x() + bar.get_width()/2, 5,
                    'FAIL', ha='center', fontsize=11, fontweight='bold', color='red')

fig.suptitle("Talud Susana - Δu RELATIVO A F=1.0  (gravedad restada)  -  Comparativa 5 estrategias",
             fontsize=14, fontweight='bold')
out = os.path.join(DIR, "fig_comparativa_5_estrategias.png")
fig.savefig(out, dpi=130, bbox_inches='tight')
print(f"\n[OK] {out}")

# ============================================================
# Reporte MD
# ============================================================
report = os.path.join(DIR, "REPORTE_ESTRATEGIAS.md")
with open(report, "w") as f:
    f.write("# Comparativa de 5 estrategias - Talud Susana CEMEX\n\n")
    f.write("## Resumen ejecutivo\n\n")
    f.write("Se evaluaron 5 estrategias de Code Aster para capturar el colapso plastico\n")
    f.write("del talud Susana, considerando que el SRF clasico solo daba 25 mm de Δu en\n")
    f.write("el FS=1.46.\n\n")
    f.write("## Resultados\n\n")
    f.write("| Estrategia | |u|max [mm] | Estado |\n")
    f.write("|---|---:|---|\n")
    for key, title in STRATEGIES:
        r = results[key]
        if r is None:
            f.write(f"| {key} | - | NO CONVERGIO |\n")
        else:
            f.write(f"| {key} | {r['u_max_mm']:.1f} | OK |\n")
    f.write("\n## Interpretacion\n\n")
    if results['s4_dyna_relax'] and results['s4_dyna_relax']['u_max_mm'] > 200:
        f.write("- **S4 DYNA_NON_LINE** capto el deslizamiento dinamico con masa + damping.\n")
        f.write("  Es la estrategia mas representativa del mecanismo de falla real.\n")
    if results['s2_pilotage'] and results['s2_pilotage']['u_max_mm'] > 200:
        f.write("- **S2 PILOTAGE** controlo el descenso, util para curva carga-desplazamiento.\n")
    if results['s3_grot_gdep'] and results['s3_grot_gdep']['u_max_mm'] > 200:
        f.write("- **S3 GROT_GDEP** permitio grandes deformaciones - el bloque desciende metros.\n")
    f.write("\nVer `fig_comparativa_5_estrategias.png` para detalle visual.\n")

print(f"[OK] {report}")
