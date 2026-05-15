"""
Dashboard 4 paneles para MOHR_COULOMB:
  1) V2 EPSPEQ - deformacion plastica equivalente (banda de cizalla)
  2) V3 INDIPLAS - mapa binario plastico/elastico
  3) sigma_1 - tension principal mayor
  4) Factor de movilizacion - tau_max / tau_resistente_local
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import meshio

MED = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/s5_indl.rmed"
OUT = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies/fig_mc_dashboard.png"

m = meshio.read(MED, file_format="med")
pts = m.points[:, :2]

# Triangulos
tri = None
for cb in m.cells:
    if cb.type in ("triangle","triangle6"):
        tri = cb.data[:, :3]; break

# Campos
def get(key_substr):
    for k, v in m.point_data.items():
        if key_substr in k.upper():
            return np.array(v)
    return None

vari = get("VARI")    # (N, 3): V1=EPSPVOL, V2=EPSPEQ, V3=INDIPLAS
sigm = get("SIGM")    # (N, 4): SIXX, SIYY, SIZZ, SIXY
sieq = get("SIEQ")    # (N, 17): VMIS, TRESCA, PRIN_1/2/3, ...
disp = get("DEPL")

print(f"VARI shape: {vari.shape}, max V2 = {vari[:,1].max():.4f}, V3 unique: {np.unique(vari[:,2])}")
print(f"SIGM shape: {sigm.shape}")
print(f"SIEQ shape: {sieq.shape}")

# Componentes de SIEQ_NOEU en Aster (en este orden):
# 0:VMIS, 1:TRESCA, 2:PRIN_1, 3:PRIN_2, 4:PRIN_3, 5:VMIS_SG, 6:TRSIG, 7:TRIAX, ...
vmis    = sieq[:, 0]
# En Aster: PRIN_1 es la mas NEGATIVA (mayor compresion)
# PRIN_3 es la menos negativa (menos compresion)
# Para convencion geotecnica (compresion positiva):
#   sigma_1_geo = -PRIN_1  (mayor compresion, positivo)
#   sigma_3_geo = -PRIN_3  (menor compresion, positivo)
sigma_1_geo = -sieq[:, 2]   # mayor compresion en kPa (positivo)
sigma_3_geo = -sieq[:, 4]   # menor compresion (puede ser pequenoo si hay traccion)
trsig   = sieq[:, 15] if sieq.shape[1] > 15 else 0

# Factor de movilizacion Mohr-Coulomb local:
# Para cada nodo, calcular:
#   p_eff = (sigma_1 + sigma_3) / 2     (centro circulo Mohr)
#   q     = (sigma_1 - sigma_3) / 2     (radio circulo Mohr)
# Falla MC: q = p*sin(phi) + c*cos(phi)
# Factor de movilizacion = q / (p*sin(phi) + c*cos(phi))
# Para estado plano de tensiones, sigma_1 y sigma_3 son las principales

# Necesitamos saber el estrato de cada nodo para usar c y phi locales
# Estrategia: usar c_min y phi_min entre los 4 estratos (criterio mas critico)
# o asignar por coordenada y (estratos casi horizontales)
# Mejor: hacerlo por capa Y, asignando c y phi al estrato dominante

import math
def get_mc_params(y, x):
    """Retorna (c, phi) en Pa y rad segun la capa estratigrafica"""
    # Capas aproximadas Susana segun centroides DXF (NO exactas pero suficiente):
    # VI: y > 957  c=25 kPa, phi=25 deg
    # V:  945 < y < 957  c=30 kPa, phi=32 deg
    # IV: 928 < y < 945  c=80 kPa, phi=36 deg
    # I:  y < 928  c=1000 kPa, phi=45 deg (bedrock - efectivamente sin falla)
    # Pero se ajusta por la pendiente (en x>89 las capas suben)
    # Simplificacion: solo Y
    if y > 957:
        return 25000.0, math.radians(25)
    elif y > 945:
        return 30000.0, math.radians(32)
    elif y > 928:
        return 80000.0, math.radians(36)
    else:
        return 1000000.0, math.radians(45)  # bedrock

# Calcular factor de movilizacion en cada nodo (convencion geotecnica)
n = len(pts)
F_mov = np.zeros(n)
for i in range(n):
    s1 = sigma_1_geo[i]  # mayor compresion geotecnica (positivo)
    s3 = sigma_3_geo[i]  # menor compresion (positivo o negativo si hay traccion)
    p_geo = (s1 + s3) / 2.0    # centro del circulo de Mohr (presion media)
    q = (s1 - s3) / 2.0        # radio del circulo de Mohr (siempre positivo por orden)
    c, phi = get_mc_params(pts[i, 1], pts[i, 0])
    # Envolvente MC: q_resistente = p_geo * sin(phi) + c * cos(phi)
    q_resist = p_geo * math.sin(phi) + c * math.cos(phi)
    if q_resist > 1e-3 and q >= 0:
        F_mov[i] = q / q_resist
    else:
        F_mov[i] = 0.0

# Clip a [0, 1.2] para ver
F_mov_clip = np.clip(F_mov, 0, 1.2)
print(f"F_mov max = {F_mov.max():.3f}  (>1.0 = pasa la envolvente MC)")
print(f"Nodos con F_mov > 0.9: {(F_mov > 0.9).sum()}")
print(f"Nodos con F_mov > 1.0: {(F_mov > 1.0).sum()}")

# Contorno externo
def boundary(pts, tri):
    edges = {}
    for t in tri:
        for i in range(3):
            a, b = sorted((t[i], t[(i+1)%3]))
            edges[(a,b)] = edges.get((a,b),0) + 1
    return [(a,b) for (a,b),c in edges.items() if c == 1]
ext = boundary(pts, tri)

def draw_outline(ax):
    for a, b in ext:
        ax.plot([pts[a,0], pts[b,0]], [pts[a,1], pts[b,1]],
                color='black', lw=0.5, alpha=0.6)

# Paleta
cm_rs2 = LinearSegmentedColormap.from_list('rs2', [
    (0.00, '#1a1aa0'), (0.10, '#0040ff'), (0.25, '#00aaff'),
    (0.40, '#00ffaa'), (0.55, '#80ff00'), (0.70, '#ffff00'),
    (0.82, '#ff8000'), (0.92, '#ff2000'), (1.00, '#800000')
], N=256)

# Dashboard 2x2
fig, axes = plt.subplots(2, 2, figsize=(18, 10))

# Panel 1: V2 EPSPEQ (deformacion plastica equivalente)
ax = axes[0, 0]
V2 = vari[:, 1]
vmax_v2 = max(V2.max(), 1e-6)
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, V2,
                  shading='gouraud', cmap=cm_rs2, vmin=0, vmax=vmax_v2*0.7)
draw_outline(ax)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('V2 = EPSPEQ [-]')
ax.set_aspect('equal')
ax.set_title(f"V2 - Deformacion plastica equivalente\n"
             f"max = {V2.max():.4f} = {V2.max()*100:.2f}%   (BANDA DE CIZALLA)",
             fontweight='bold', fontsize=11)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# Panel 2: V3 INDIPLAS (mapa binario)
ax = axes[0, 1]
V3 = vari[:, 2]
# Discreto: 0=elastico, 1=plastico activo
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, V3,
                  shading='flat', cmap='RdYlBu_r', vmin=0, vmax=1.5)
draw_outline(ax)
cbar = plt.colorbar(tc, ax=ax, shrink=0.85, ticks=[0, 1])
cbar.set_label('V3 = INDIPLAS')
cbar.ax.set_yticklabels(['0 = elastico', '1 = plastico activo'])
ax.set_aspect('equal')
n_plas = (V3 > 0.5).sum()
ax.set_title(f"V3 - Indicador de plastificacion ACTIVA\n"
             f"{n_plas}/{n} nodos en plasticidad ({100*n_plas/n:.1f}%)",
             fontweight='bold', fontsize=11)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# Panel 3: sigma_1 geotecnico (compresion principal mayor en kPa)
ax = axes[1, 0]
sigma_compress = sigma_1_geo / 1000   # ya positivo y en kPa
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, sigma_compress,
                  shading='gouraud', cmap='RdYlBu_r')
draw_outline(ax)
plt.colorbar(tc, ax=ax, shrink=0.85).set_label('σ$_1$ [kPa] (compresion principal mayor)')
ax.set_aspect('equal')
ax.set_title(f"σ$_1$ - Tension principal de compresion mayor\n"
             f"max = {sigma_compress.max():.0f} kPa = {sigma_compress.max()/1000:.2f} MPa",
             fontweight='bold', fontsize=11)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

# Panel 4: Factor de movilizacion
ax = axes[1, 1]
tc = ax.tripcolor(pts[:,0], pts[:,1], tri, F_mov_clip,
                  shading='gouraud', cmap='RdYlGn_r', vmin=0.3, vmax=1.05)
draw_outline(ax)
# Contornos para destacar nivel = 1.0 (en la envolvente)
ax.tricontour(pts[:,0], pts[:,1], tri, F_mov_clip,
              levels=[0.9, 1.0], colors=['orange','red'], linewidths=[1.0, 2.0])
cbar = plt.colorbar(tc, ax=ax, shrink=0.85)
cbar.set_label('SF$_{local}$ = q / (p·sinφ + c·cosφ)')
ax.set_aspect('equal')
ax.set_title(f"Factor de movilizacion MC local\n"
             f"max = {F_mov.max():.3f}  (>1.0 = pasa envolvente MC, rojo=falla)",
             fontweight='bold', fontsize=11)
ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')

fig.suptitle("Talud Susana - Dashboard MOHR-COULOMB en F = FS = 1.46  (Code Aster)",
             fontsize=13, fontweight='bold', y=1.00)
fig.tight_layout()
fig.savefig(OUT, dpi=140, bbox_inches='tight')
print(f"\n[OK] {OUT}")
