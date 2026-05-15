"""
Genera malla 2D del talud para SRF en Code Aster.

Geometria:
  - Altura H = 10 m
  - Pendiente 1V:1.5H (33.69 grados)
  - Dominio: 40 m x 20 m
  - Elementos: TRI6 (cuadraticos) para mejor captura de deformacion plastica

Salida:
  - talud.med  (formato MED para Code Aster)
"""
import gmsh
import sys
import os

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
MED_PATH = os.path.join(OUT_DIR, "talud.med")
UNV_PATH = os.path.join(OUT_DIR, "talud.unv")

# ----------------- Slide2/RS2 benchmark geometry -----------------
# 6 puntos:
#  A (20,20)  esq inf izq
#  B (70,20)  esq inf der
#  C (70,35)  esq sup der
#  D (50,35)  corona del talud
#  E (30,25)  pie del talud
#  F (20,25)  esq sup izq
# Altura efectiva del talud H = 35 - 25 = 10 m
# Longitud horizontal del talud = 50 - 30 = 20 m
# Pendiente: 1V:2H (beta = 26.57 deg)

A_xy = (20.0, 20.0)
B_xy = (70.0, 20.0)
C_xy = (70.0, 35.0)
D_xy = (50.0, 35.0)
E_xy = (30.0, 25.0)
F_xy = (20.0, 25.0)

LC_FAR  = 2.5
LC_NEAR = 0.6

# ----------------- gmsh -----------------
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 1)
gmsh.model.add("talud")

# Puntos
pA = gmsh.model.geo.addPoint(A_xy[0], A_xy[1], 0.0, LC_FAR)
pB = gmsh.model.geo.addPoint(B_xy[0], B_xy[1], 0.0, LC_FAR)
pC = gmsh.model.geo.addPoint(C_xy[0], C_xy[1], 0.0, LC_NEAR)
pD = gmsh.model.geo.addPoint(D_xy[0], D_xy[1], 0.0, LC_NEAR)  # corona der
pE = gmsh.model.geo.addPoint(E_xy[0], E_xy[1], 0.0, LC_NEAR)  # pie inclinado
pF = gmsh.model.geo.addPoint(F_xy[0], F_xy[1], 0.0, LC_FAR)

# Lineas (anti-horario)
L_bot   = gmsh.model.geo.addLine(pA, pB)   # base    (BASE)
L_right = gmsh.model.geo.addLine(pB, pC)   # der     (DER)
L_top_r = gmsh.model.geo.addLine(pC, pD)   # corona  (CORONA)
L_slope = gmsh.model.geo.addLine(pD, pE)   # talud   (TALUD)
L_top_l = gmsh.model.geo.addLine(pE, pF)   # pie hz  (PIE_HZ)
L_left  = gmsh.model.geo.addLine(pF, pA)   # izq     (IZQ)

# Curva cerrada y superficie
loop = gmsh.model.geo.addCurveLoop([L_bot, L_right, L_top_r, L_slope, L_top_l, L_left])
surf = gmsh.model.geo.addPlaneSurface([loop])

gmsh.model.geo.synchronize()

# ----------------- grupos fisicos (groups MED -> Aster) -----------------
# Volumen (en 2D = superficie)
gmsh.model.addPhysicalGroup(2, [surf], tag=1, name="SUELO")

# Bordes
gmsh.model.addPhysicalGroup(1, [L_bot],   tag=11, name="BASE")
gmsh.model.addPhysicalGroup(1, [L_left],  tag=12, name="IZQ")
gmsh.model.addPhysicalGroup(1, [L_right], tag=13, name="DER")
gmsh.model.addPhysicalGroup(1, [L_top_r], tag=14, name="PIE_HZ")
gmsh.model.addPhysicalGroup(1, [L_slope], tag=15, name="TALUD")
gmsh.model.addPhysicalGroup(1, [L_top_l], tag=16, name="CORONA")

# Refinamiento: campo de tamaño cerca del talud
gmsh.model.mesh.field.add("Distance", 1)
gmsh.model.mesh.field.setNumbers(1, "CurvesList", [L_slope, L_top_r])
gmsh.model.mesh.field.setNumber(1, "Sampling", 100)

gmsh.model.mesh.field.add("Threshold", 2)
gmsh.model.mesh.field.setNumber(2, "InField", 1)
gmsh.model.mesh.field.setNumber(2, "SizeMin", LC_NEAR)
gmsh.model.mesh.field.setNumber(2, "SizeMax", LC_FAR)
gmsh.model.mesh.field.setNumber(2, "DistMin", 1.0)
gmsh.model.mesh.field.setNumber(2, "DistMax", 8.0)

gmsh.model.mesh.field.setAsBackgroundMesh(2)

# Mallar con elementos lineales TRI3 (mas robustos para plasticidad)
gmsh.option.setNumber("Mesh.ElementOrder", 1)
gmsh.option.setNumber("Mesh.Algorithm", 6)
gmsh.model.mesh.generate(2)

# gmsh 4.15 fuerza MED 4.x lo cual Aster 13.4 no lee.
# Alternativa: exportar formato Universal (.unv) que Aster lee nativo via PRE_IDEAS
gmsh.option.setNumber("Mesh.MedFileMinorVersion", 0)
gmsh.write(MED_PATH)        # genera MED 4.x (no usable por Aster 13.4)
gmsh.write(UNV_PATH)        # I-DEAS Universal File - leeible por Aster

# Tambien guardar VTK para inspeccion rapida
gmsh.write(MED_PATH.replace(".med", ".vtk"))

print(f"\n[OK] Malla escrita: {MED_PATH}")
print(f"     Geometria Slide2/RS2 benchmark: H=10m, talud 1V:2H (50x15 m)")

# Stats
n_nodes = len(gmsh.model.mesh.getNodes()[0])
print(f"     Nodos totales: {n_nodes}")

gmsh.finalize()
