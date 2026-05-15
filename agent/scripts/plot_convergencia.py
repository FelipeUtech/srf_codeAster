"""
Curva de convergencia del SRF Susana.

Lee:
  - srf_results.txt  -> tabla F vs u_max (puntos convergidos)
  - srf_susana.mess  -> iteraciones internas de Newton-Raphson en cada etapa

Genera dashboard con:
  1. F vs u_max  con asintota cerca del FS
  2. F vs Δu/ΔF (sensibilidad - identifica la asintota)
  3. Residuos de Newton en cada etapa (RESI_GLOB_RELA por iteracion)
  4. Numero de iteraciones de Newton por etapa F
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run"
RESULTS = os.path.join(RUN_DIR, "srf_results.txt")
MESS    = os.path.join(RUN_DIR, "srf_susana.mess")
OUT     = os.path.join(RUN_DIR, "fig_convergencia.png")

# ============================================================
# 1) Leer puntos convergidos F vs u_max
# ============================================================
F_list = []; u_list = []; ok_list = []
with open(RESULTS) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"): continue
        parts = line.split()
        if len(parts) >= 3:
            try:
                Fv = float(parts[0]); ok = int(parts[1]); uv = float(parts[2])
                F_list.append(Fv); u_list.append(uv); ok_list.append(ok)
            except ValueError: pass

F_arr = np.array(F_list); u_arr = np.array(u_list); ok_arr = np.array(ok_list)
mask_ok = (ok_arr == 1) & (u_arr > 0)
F_ok = F_arr[mask_ok]; u_ok = u_arr[mask_ok] * 1000
FS = F_ok.max()
F_div = F_arr[ok_arr == 0].min() if (ok_arr == 0).any() else None

print(f"FS = {FS:.3f}")
print(f"Convergidos: {len(F_ok)}, divergidos: {(ok_arr==0).sum()}")

# Derivada local du/dF
if len(F_ok) >= 2:
    dudF = np.gradient(u_ok, F_ok)
else:
    dudF = np.zeros_like(u_ok)

# ============================================================
# 2) Parsear iteraciones Newton del .mess
# Buscar bloques tipo:
#   |     0        X | 1.00956E-04  X | 8.43815E+00    |TANGENTE        |
#   |     1        X | 5.98319E-02  X | 5.00232E+03    |TANGENTE        |
# Cada bloque pertenece a un Time of computation:  X.XXX
# ============================================================
iter_residus = []   # lista de listas: [[(iter, resi_rel), ...]_step1, ...]
current_step = []
current_inst = None
time_of_step = []

iter_pat = re.compile(r'^\|\s+(\d+)\s+([X ])\s+\|\s+([\d.E+\-]+)\s+[X ]\s+\|\s+([\d.E+\-]+)\s+\|')
inst_pat = re.compile(r'Time of computation:\s+([\d.E+\-]+)')

with open(MESS) as f:
    for line in f:
        m_inst = inst_pat.search(line)
        if m_inst:
            if current_step:
                iter_residus.append(current_step)
                time_of_step.append(current_inst)
            current_step = []
            current_inst = float(m_inst.group(1))
            continue
        m_it = iter_pat.match(line)
        if m_it:
            try:
                it_n = int(m_it.group(1))
                resi = float(m_it.group(3))
                current_step.append((it_n, resi))
            except ValueError: pass
if current_step:
    iter_residus.append(current_step)
    time_of_step.append(current_inst)

print(f"Bloques Newton parseados: {len(iter_residus)}")
print(f"INST range: {min(time_of_step):.2f} - {max(time_of_step):.2f}")

# Asociar cada bloque a un F del SRF.
# INST 0->1 = BASE (F=0.5)
# INST 1->2 = primer step (F del F_LIST[1])
# Etc.
# Si max INST = 11 -> 10 etapas en bucle SRF
F_LIST_VAL = [0.5, 0.8, 1.0, 1.2, 1.3, 1.35, 1.4, 1.42, 1.44, 1.46, 1.48]

def F_for_inst(inst):
    idx = int(inst)  # 0,1,2,... = etapa
    if idx >= len(F_LIST_VAL): idx = len(F_LIST_VAL) - 1
    return F_LIST_VAL[idx]

# Numero de iteraciones por etapa F
iter_count_per_F = {}
for block, inst in zip(iter_residus, time_of_step):
    f_val = F_for_inst(inst)
    iter_count_per_F.setdefault(f_val, []).append(len(block))

# Convertir a F -> total iteraciones, max iteraciones
F_keys = sorted(iter_count_per_F.keys())
F_total_iters = [sum(iter_count_per_F[f]) for f in F_keys]
F_max_iters   = [max(iter_count_per_F[f]) for f in F_keys]

# Residuos del ultimo INST de cada etapa F (la sub-iteracion mas dificil)
F_last_residus = {}
for block, inst in zip(iter_residus, time_of_step):
    f_val = F_for_inst(inst)
    if not F_last_residus.get(f_val) or len(block) > len(F_last_residus[f_val]):
        F_last_residus[f_val] = block

# ============================================================
# 3) Dashboard 2x2
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(16, 10))

# Panel (a): F vs u_max - curva clasica de convergencia SRF
ax = axes[0, 0]
ax.plot(F_ok, u_ok, 'o-', color='#0a1f3d', lw=2.4, ms=9, label='Convergido')
if F_div is not None:
    ax.axvline(F_div, color='#c9302c', ls='--', lw=2, label=f'Divergencia F={F_div:.2f}')
ax.axvline(FS, color='#d4af37', ls=':', lw=2.8, label=f'FS = {FS:.3f}')
ax.set_xlabel('Factor de reduccion F', fontsize=11)
ax.set_ylabel('u_max [mm]', fontsize=11)
ax.set_title('(a) Curva SRF clasica: F vs u_max', fontweight='bold')
ax.grid(alpha=0.3)
ax.legend(loc='upper left', fontsize=10)

# Panel (b): F vs du/dF (sensibilidad - identifica asintota)
ax = axes[0, 1]
ax.plot(F_ok, dudF, 's-', color='#1d6e8a', lw=2.2, ms=8)
ax.axvline(FS, color='#d4af37', ls=':', lw=2.8, label=f'FS = {FS:.3f}')
ax.set_xlabel('Factor de reduccion F', fontsize=11)
ax.set_ylabel('du/dF [mm]', fontsize=11)
ax.set_title('(b) Sensibilidad du/dF  (crecimiento exponencial cerca FS)', fontweight='bold')
ax.set_yscale('log')
ax.grid(alpha=0.3, which='both')
ax.legend(loc='upper left', fontsize=10)

# Panel (c): Residuos de Newton para cada etapa F (la ultima sub-iteracion)
ax = axes[1, 0]
cmap = plt.cm.viridis(np.linspace(0, 1, len(F_last_residus)))
for color, f_val in zip(cmap, sorted(F_last_residus.keys())):
    block = F_last_residus[f_val]
    if len(block) < 2: continue
    its = [b[0] for b in block]
    res = [b[1] for b in block]
    ax.semilogy(its, res, 'o-', color=color, lw=1.5, ms=4,
                label=f'F={f_val:.2f}')
ax.axhline(1e-4, color='gray', ls='--', lw=1, label='Tolerancia 1e-4')
ax.set_xlabel('Iteracion de Newton', fontsize=11)
ax.set_ylabel('RESI_GLOB_RELA  [-]', fontsize=11)
ax.set_title('(c) Residuos Newton-Raphson  (peor sub-iteracion de cada F)',
             fontweight='bold')
ax.grid(alpha=0.3, which='both')
ax.legend(loc='upper right', fontsize=8, ncol=2)

# Panel (d): Costo computacional - total iteraciones de Newton por etapa F
ax = axes[1, 1]
bar_colors = ['#0a1f3d' if f <= FS else '#c9302c' for f in F_keys]
ax.bar(range(len(F_keys)), F_total_iters, color=bar_colors, alpha=0.8,
       edgecolor='black', lw=0.5)
ax.set_xticks(range(len(F_keys)))
ax.set_xticklabels([f'{f:.2f}' for f in F_keys], rotation=45)
ax.set_xlabel('Factor F', fontsize=11)
ax.set_ylabel('Total iteraciones Newton', fontsize=11)
ax.set_title('(d) Costo computacional por etapa F\n(rojo = divergencia)',
             fontweight='bold')
ax.grid(alpha=0.3, axis='y')

# Anotaciones sobre cada barra
for i, (f, n) in enumerate(zip(F_keys, F_total_iters)):
    ax.text(i, n+1, str(n), ha='center', fontsize=9, fontweight='bold')

fig.suptitle(f"Talud Susana - Convergencia del bucle SRF Code Aster  |  FS = {FS:.3f}",
             fontsize=14, fontweight='bold', y=1.00)
fig.tight_layout()
fig.savefig(OUT, dpi=140, bbox_inches='tight')
print(f"\n[OK] {OUT}")

# Resumen textual
print("\n" + "="*60)
print("RESUMEN CONVERGENCIA")
print("="*60)
print(f"  FS encontrado:           {FS:.3f}")
print(f"  Primer F divergente:     {F_div}")
print(f"  Numero de etapas F:      {len(F_ok)} convergidas + {(ok_arr==0).sum()} divergidas")
print(f"  Total iter Newton:       {sum(F_total_iters)}")
print(f"  Iteraciones por F (max): {max(F_total_iters)} en F={F_keys[F_total_iters.index(max(F_total_iters))]:.2f}")
print(f"  Tasa de convergencia:    {sum(F_total_iters)/len(F_ok):.1f} iter/F en promedio")
