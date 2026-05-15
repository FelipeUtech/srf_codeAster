"""
LEM Susana con pyslope - Bishop + Spencer convencional.

Aproximacion: idealizo el talud Susana como un talud con estratos horizontales
equivalentes (Dearman VI/V/IV/I) y dejo que pyslope busque la superficie circular
critica automaticamente.

pyslope hace busqueda interna de superficies circulares con Bishop simplificado
y reporta el FS_min.
"""
import os, sys
import pyslope
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = "/Users/felipeuribe/claudeCode/srf-agent/examples/susana_run"
os.makedirs(OUT_DIR, exist_ok=True)


# ============================================================
# Geometria equivalente del talud Susana
# ============================================================
# Del DXF: el talud descendente va de x=89 (y=948) a x=113 (y=925)
# Altura total del macizo = 973 - 911 = 62 m
# Pero el talud "activo" (parte que cae) tiene:
#   altura H = 948 - 925 = 23 m
#   pendiente horizontal = 113 - 89 = 24 m
#   angulo = atan(23/24) = 43.8 deg
#
# Espesores de estrato (medidos en el centro del talud, x~100):
#   VI: 947 - 925 = NO existe ahi (VI se acuna a x~89)
#   V:  938 - 925 (no aflora bajo el talud)
#   IV: ~927 - 947 m  (12 m, ya bajo el pie)
#   I:  bedrock 911 - ~927 m
#
# Idealizacion conservativa: talud de altura H=23m, beta=44 deg
# con 4 estratos de espesores medidos en el eje del talud

# Espesores tipicos (profundidad acumulada desde el terreno - top down):
# VI espesor 6 m (suelo residual superior)
# V  espesor 9 m
# IV espesor 13 m
# I  bedrock (infinito hacia abajo)

mat_VI = pyslope.Material(unit_weight=18, friction_angle=25, cohesion=25,
                          depth_to_bottom=6.0, name="VI Suelo residual", color="#e07a5f")
mat_V  = pyslope.Material(unit_weight=19, friction_angle=32, cohesion=30,
                          depth_to_bottom=15.0, name="V Roca meteorizada", color="#7fbf7f")
mat_IV = pyslope.Material(unit_weight=21, friction_angle=36, cohesion=80,
                          depth_to_bottom=28.0, name="IV Roca alterada", color="#f4b860")
mat_I  = pyslope.Material(unit_weight=26, friction_angle=45, cohesion=1000,
                          depth_to_bottom=50.0, name="I Bedrock (rigido)", color="#9bc4e2")

# Talud H=23 m, angulo 44 deg
slope = pyslope.Slope(height=23, angle=44, length=None)
slope.set_materials(mat_VI, mat_V, mat_IV, mat_I)
slope.update_analysis_options(slices=50, iterations=2000, tolerance=1e-3)

print("=" * 60)
print("LEM Susana con pyslope - Bishop simplificado")
print("=" * 60)
print(f"  Talud H = 23 m, angulo = 44 deg")
print(f"  4 estratos Dearman:")
print(f"    VI (top, 6m):  c=25 kPa, phi=25°")
print(f"    V  (9m):       c=30 kPa, phi=32°")
print(f"    IV (13m):      c=80 kPa, phi=36°")
print(f"    I  (bedrock):  c=1000 kPa, phi=45°  (efectivamente elastico)")

print("\nCorriendo busqueda de superficie critica...")
slope.analyse_slope()

FS_min = slope.get_min_FOS()
print(f"\n>>> FS minimo (Bishop simplificado, pyslope): {FS_min:.3f}")

circle = slope.get_min_FOS_circle()
print(f">>> Superficie critica circular:")
print(f"    xc = {circle[0]:.2f} m")
print(f"    yc = {circle[1]:.2f} m")
print(f"    R  = {circle[2]:.2f} m")

end_pts = slope.get_min_FOS_end_points()
print(f"    Puntos de entrada/salida: {end_pts}")


# ============================================================
# Figura nativa de pyslope (talud + superficie critica)
# ============================================================
fig = slope.plot_critical()
out1 = os.path.join(OUT_DIR, "fig_pyslope_critical.png")
# pyslope retorna plotly; guardar como PNG con kaleido
fig.write_image(out1, width=1400, height=600, scale=2)
print(f"\n[OK] {out1}")

# Plot todos los planes evaluados
fig2 = slope.plot_all_planes()
out2 = os.path.join(OUT_DIR, "fig_pyslope_all_planes.png")
fig2.write_image(out2, width=1400, height=600, scale=2)
print(f"[OK] {out2}")


# ============================================================
# Comparativa FS Aster vs pyslope
# ============================================================
FS_ASTER = 1.46
print("\n" + "=" * 60)
print("COMPARATIVA Aster SRF vs pyslope (Bishop)")
print("=" * 60)
print(f"  Code Aster SRF (FEM Mohr-Coulomb, malla 12k):  FS = {FS_ASTER:.3f}")
print(f"  pyslope Bishop simplificado (LEM circular):    FS = {FS_min:.3f}")
print(f"  Diferencia: {(FS_min-FS_ASTER)/FS_ASTER*100:+.1f}%")
print()
print("Tipica diferencia FEM vs LEM: 5-15% (FEM suele ser mas alto)")
