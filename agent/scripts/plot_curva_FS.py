"""Plot de la curva F vs u_max a partir de srf_results.txt"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("results")
ap.add_argument("--out", default="fig_curva_FS.png")
ap.add_argument("--title", default="SRF Code Aster")
args = ap.parse_args()

rows = []
with open(args.results) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 3:
            try:
                F = float(parts[0]); ok = int(parts[1])
                um = float(parts[2]) if parts[2] != "nan" else np.nan
                rows.append((F, ok, um))
            except ValueError:
                pass

rows = sorted(set(rows))
F_arr  = np.array([r[0] for r in rows])
ok_arr = np.array([r[1] for r in rows])
u_arr  = np.array([r[2] for r in rows])

FS_idx = np.where(ok_arr == 1)[0]
FS = F_arr[FS_idx].max() if len(FS_idx) else np.nan
first_div = F_arr[ok_arr == 0].min() if (ok_arr == 0).any() else np.nan

# Filtrar el F=0.5 BASE (u=0 placeholder) para el plot
mask_plot = (ok_arr == 1) & (u_arr > 0)

fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(F_arr[mask_plot], u_arr[mask_plot]*1000, 'o-',
        color='#0a1f3d', lw=2.2, ms=8, label='Convergido')
if (ok_arr == 0).any():
    ax.axvline(first_div, color='#c9302c', ls='--', lw=1.8,
               label=f'Divergencia F={first_div:.2f}')
ax.axvline(FS, color='#d4af37', ls=':', lw=2.5,
           label=f'FS = {FS:.3f}')

ax.set_xlabel("Factor de reduccion F", fontsize=11)
ax.set_ylabel("Desplazamiento maximo en superficie [mm]", fontsize=11)
ax.set_title(args.title, fontsize=12, fontweight='bold')
ax.grid(alpha=0.35)
ax.legend(loc='upper left', fontsize=10, framealpha=0.95)
fig.tight_layout()
fig.savefig(args.out, dpi=150)
print(f"[OK] {args.out}  (FS = {FS:.3f}, primera divergencia F = {first_div})")
