"""
Postproceso del analisis SRF en Code Aster.

Lee:
  - srf_talud_states.rmed (campos del ultimo F convergido)
  - srf_results.txt       (tabla F vs convergencia vs u_max si quedo guardada)

Produce:
  - fig_curva_FS.png         (F vs u_max -> identificacion del FS)
  - fig_superficie_falla.png (contornos de deformacion plastica equivalente)
  - fig_deformada.png        (malla deformada con vectores de desplazamiento)
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import meshio

CASE_DIR = os.path.dirname(os.path.abspath(__file__))

# ---------- 1) Curva F vs u_max ----------
LOG_TXT = os.path.join(CASE_DIR, "srf_results.txt")
# Aster escribe a /tmp/srf_results.txt dentro del contenedor; copiamos via run_aster.sh
# (si no aparece, mirar srf_talud.mess para extraer los prints)

def parse_srf_log():
    """Lee tabla F u_max desde srf_results.txt o srf_talud.mess."""
    candidates = [LOG_TXT, os.path.join(CASE_DIR, "srf_talud.mess")]
    for path in candidates:
        if not os.path.exists(path):
            continue
        rows = []
        with open(path) as f:
            for line in f:
                line = line.strip()
                # formato srf_results.txt: F  converged  u_max
                if line and not line.startswith("#"):
                    parts = line.split()
                    if len(parts) >= 3 and parts[1] in ("0","1"):
                        try:
                            F = float(parts[0]); ok = int(parts[1])
                            um = float(parts[2]) if parts[2] != "nan" else np.nan
                            rows.append((F, ok, um))
                        except ValueError:
                            pass
                # formato impreso en .mess: "[SRF] F=1.200  CONV  u_max = 12.34 mm"
                if line.startswith("[SRF]") and "F=" in line:
                    try:
                        F = float(line.split("F=")[1].split()[0])
                        if "CONV" in line:
                            um_mm = float(line.split("=")[-1].split()[0])
                            rows.append((F, 1, um_mm * 1e-3))
                        elif "DIVERG" in line:
                            rows.append((F, 0, np.nan))
                    except Exception:
                        pass
        if rows:
            return rows
    return []

rows = parse_srf_log()
if not rows:
    print("[WARN] No se encontro tabla SRF. Reintentar tras la corrida.")
    sys.exit(0)

# Dedup por F (puede haber duplicados entre log y mess)
rows = sorted(set(rows), key=lambda r: r[0])
F_arr  = np.array([r[0] for r in rows])
ok_arr = np.array([r[1] for r in rows])
u_arr  = np.array([r[2] for r in rows])

FS_idx = np.where(ok_arr == 1)[0]
FS     = F_arr[FS_idx].max() if len(FS_idx) else np.nan
first_div = F_arr[np.where(ok_arr == 0)[0]].min() if (ok_arr == 0).any() else np.nan

print(f"[FS] Factor de seguridad por SRF = {FS:.3f}")
print(f"     Primera divergencia: F = {first_div}")

# Plot F vs u_max
fig, ax = plt.subplots(figsize=(7.5, 5.0))
mask = ok_arr == 1
ax.plot(F_arr[mask], u_arr[mask]*1000, 'o-', color='#0a1f3d', lw=2, ms=7,
        label='Convergido')
if (ok_arr == 0).any():
    ax.axvline(first_div, color='#c9302c', ls='--', lw=1.5,
               label=f'Divergencia F={first_div:.2f}')

ax.axvline(FS, color='#d4af37', ls=':', lw=2.5,
           label=f'FS = {FS:.3f}')

ax.set_xlabel("Factor de reduccion F", fontsize=11)
ax.set_ylabel("Desplazamiento maximo en cara del talud [mm]", fontsize=11)
ax.set_title("Slide2/RS2 Benchmark Ch.1 - SRF Code Aster (Mohr-Coulomb, $\\psi$=0)\n"
             "Talud 1V:2H, H=10m, c'=3 kPa, $\\varphi$'=19.6°, $\\gamma$=20 kN/m$^3$, malla 1608 nodos",
             fontsize=11)
ax.grid(alpha=0.3)
ax.legend(loc='upper left', fontsize=10)

fig.tight_layout()
fig.savefig(os.path.join(CASE_DIR, "fig_curva_FS.png"), dpi=150)
print(f"[OK] fig_curva_FS.png")

# ---------- 2) Lectura del estado en F = FS ----------
RMED = os.path.join(CASE_DIR, "srf_talud_states.rmed")
if not os.path.exists(RMED):
    print(f"[WARN] {RMED} no existe todavia")
    sys.exit(0)

# meshio lee MED; los nombres de campos depende de IMPR_RESU
try:
    mesh = meshio.read(RMED)
except Exception as e:
    print(f"[WARN] meshio no pudo leer {RMED}: {e}")
    sys.exit(0)

print("\n[INFO] Campos disponibles en RMED:")
for k in mesh.point_data.keys():
    print(f"  point_data: {k}  shape={np.array(mesh.point_data[k]).shape}")
for k in mesh.cell_data.keys():
    print(f"  cell_data:  {k}")

# Buscar desplazamiento
disp = None
for k, v in mesh.point_data.items():
    if "DEPL" in k.upper() or "DISP" in k.upper():
        disp = np.array(v)
        print(f"[INFO] Usando {k} como desplazamiento  shape={disp.shape}")
        break

pts = mesh.points  # (N, 3) -- en 2D z=0
tri_cells = None
for cb in mesh.cells:
    if cb.type in ("triangle6", "triangle"):
        tri_cells = cb.data
        break

if disp is not None and tri_cells is not None:
    # Magnitud
    u_mag = np.linalg.norm(disp[:, :2], axis=1)

    fig, ax = plt.subplots(figsize=(10, 6))
    # malla original (gris)
    ax.triplot(pts[:,0], pts[:,1], tri_cells[:, :3], color='lightgray', lw=0.3)
    # malla deformada amplificada
    scale = 50.0 if u_mag.max() < 0.05 else 10.0
    pts_d = pts[:, :2] + scale * disp[:, :2]
    tc = ax.tripcolor(pts_d[:,0], pts_d[:,1], tri_cells[:, :3],
                      u_mag*1000, shading='gouraud', cmap='RdYlBu_r')
    cbar = fig.colorbar(tc, ax=ax, shrink=0.8)
    cbar.set_label("Desplazamiento [mm]")
    ax.set_aspect('equal')
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"Malla deformada (x{scale:.0f}) en F = FS = {FS:.3f}")
    fig.tight_layout()
    fig.savefig(os.path.join(CASE_DIR, "fig_deformada.png"), dpi=150)
    print(f"[OK] fig_deformada.png")

# Buscar variable interna (deformacion plastica equivalente)
epeq = None
for k, v in mesh.point_data.items():
    if "VARI" in k.upper() or "EPLAS" in k.upper() or "EQ" in k.upper():
        epeq = np.array(v)
        if epeq.ndim > 1:
            epeq = epeq[:, 0]
        print(f"[INFO] Usando {k} como deformacion plastica  shape={np.array(v).shape}")
        break

if epeq is not None and tri_cells is not None:
    fig, ax = plt.subplots(figsize=(10, 6))
    tc = ax.tripcolor(pts[:,0], pts[:,1], tri_cells[:, :3],
                      epeq, shading='gouraud', cmap='inferno_r')
    cbar = fig.colorbar(tc, ax=ax, shrink=0.8)
    cbar.set_label("Deformacion plastica equivalente")
    ax.set_aspect('equal')
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"Superficie de falla (banda plastica) - FS = {FS:.3f}")
    fig.tight_layout()
    fig.savefig(os.path.join(CASE_DIR, "fig_superficie_falla.png"), dpi=150)
    print(f"[OK] fig_superficie_falla.png")

print("\n[DONE] Postproceso completo.")
