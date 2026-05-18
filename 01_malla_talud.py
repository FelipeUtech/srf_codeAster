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

# Constants
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
MED_PATH = os.path.join(OUT_DIR, "talud.med")
UNV_PATH = os.path.join(OUT_DIR, "talud.unv")

# Talud geometry points
A_xy = (20.0, 20.0)
B_xy = (70.0, 20.0)
C_xy = (70.0, 35.0)
D_xy = (50.0, 35.0)
E_xy = (30.0, 25.0)
F_xy = (20.0, 25.0)

# Mesh parameters
LC_FAR = 2.5
LC_NEAR = 0.6

def create_points():
    """Create points for the talud geometry."""
    pA = gmsh.model.geo.addPoint(A_xy[0], A_xy[1], 0.0, LC_FAR)
    pB = gmsh.model.geo.addPoint(B_xy[0], B_xy[1], 0.0, LC_FAR)
    pC = gmsh.model.geo.addPoint(C_xy[0], C_xy[1], 0.0, LC_NEAR)
    pD = gmsh.model.geo.addPoint(D_xy[0], D_xy[1], 0.0, LC_NEAR)  # corona der
    pE = gmsh.model.geo.addPoint(E_xy[0], E_xy[1], 0.0, LC_NEAR)  # pie inclinado
    pF = gmsh.model.geo.addPoint(F_xy[0], F_xy[1], 0.0, LC_FAR)
    return [pA, pB, pC, pD, pE, pF]

def create_lines(points):
    """Create lines for the talud geometry."""
    L_bot = gmsh.model.geo.addLine(points[0], points[1])   # base    (BASE)
    L_right = gmsh.model.geo.addLine(points[1], points[2])   # der     (DER)
    L_top_r = gmsh.model.geo.addLine(points[2], points[3])   # corona  (CORONA)
    L_slope = gmsh.model.geo.addLine(points[3], points[4])   # talud   (TALUD)
    L_top_l = gmsh.model.geo.addLine(points[4], points[5])   # pie hz  (PIE_HZ)
    L_left = gmsh.model.geo.addLine(points[5], points[0])   # izq     (IZQ)
    return [L_bot, L_right, L_top_r, L_slope, L_top_l, L_left]

def create_surface(lines):
    """Create a plane surface from the lines."""
    loop = gmsh.model.geo.addCurveLoop(lines)
    surf = gmsh.model.geo.addPlaneSurface([loop])
    return surf

def add_physical_groups(surface, lines):
    """Add physical groups for the talud geometry."""
    gmsh.model.addPhysicalGroup(2, [surface], tag=1, name="SUELO")
    gmsh.model.addPhysicalGroup(1, [lines[0]],   tag=11, name="BASE")
    gmsh.model.addPhysicalGroup(1, [lines[5]],  tag=12, name="IZQ")
    gmsh.model.addPhysicalGroup(1, [lines[1]],  tag=13, name="DER")
    gmsh.model.addPhysicalGroup(1, [lines[4]],  tag=16, name="CORONA")
    gmsh.model.addPhysicalGroup(1, [lines[2]],  tag=15, name="TALUD")
    gmsh.model.addPhysicalGroup(1, [lines[3]],  tag=14, name="PIE_HZ")

def set_mesh_fields(surface, lines):
    """Set mesh fields for the talud geometry."""
    gmsh.model.mesh.field.add("Distance", 1)
    gmsh.model.mesh.field.setNumbers(1, "CurvesList", [lines[2], lines[3]])
    gmsh.model.mesh.field.setNumber(1, "Sampling", 100)

    gmsh.model.mesh.field.add("Threshold", 2)
    gmsh.model.mesh.field.setNumber(2, "InField", 1)
    gmsh.model.mesh.field.setNumber(2, "SizeMin", LC_NEAR)
    gmsh.model.mesh.field.setNumber(2, "SizeMax", LC_FAR)
    gmsh.model.mesh.field.setNumber(2, "DistMin", 1.0)
    gmsh.model.mesh.field.setNumber(2, "DistMax", 8.0)

    gmsh.model.mesh.field.setAsBackgroundMesh(2)

def generate_mesh(surface):
    """Generate the mesh for the talud geometry."""
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)

def export_mesh():
    """Export the mesh in MED and UNV formats."""
    gmsh.option.setNumber("Mesh.MedFileMinorVersion", 0)
    gmsh.write(MED_PATH)        # generates MED 4.x (not usable by Aster 13.4)
    gmsh.write(UNV_PATH)        # I-DEAS Universal File - readable by Aster

def main():
    """Main function to generate the talud mesh."""
    try:
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.model.add("talud")

        points = create_points()
        lines = create_lines(points)
        surface = create_surface(lines)

        add_physical_groups(surface, lines)
        set_mesh_fields(surface, lines)
        generate_mesh(surface)
        export_mesh()

        print(f"\n[OK] Malla escrita: {MED_PATH}")
        print(f"     Geometria Slide2/RS2 benchmark: H=10m, talud 1V:2H (50x15 m)")

        n_nodes = len(gmsh.model.mesh.getNodes()[0])
        print(f"     Nodos totales: {n_nodes}")

    except Exception as e:
        print(f"\n[ERROR] Error al generar la malla: {e}")
    finally:
        gmsh.finalize()

if __name__ == "__main__":
    main()
