"""
Visualiza el setup del ensayo SRF (malla + condiciones de contorno).
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import meshio
import numpy as np

CASE = os.path.dirname(os.path.abspath(__file__))
mesh = meshio.read(os.path.join(CASE, "talud.vtk"))
pts  = mesh.points
tri  = None
for cb in mesh.cells:
    if cb.type in ("triangle6","triangle"):
        tri = cb.data
        break

fig, ax = plt.subplots(figsize=(11, 6))

# Malla
ax.triplot(pts[:,0], pts[:,1], tri[:, :3], color='#4d6b8c', lw=0.4, alpha=0.6)

# Contorno del talud (resaltado)
def vline(x, y0, y1, **kw): ax.plot([x,x],[y0,y1], **kw)
def hline(x0, x1, y, **kw): ax.plot([x0,x1],[y,y], **kw)
def line(x0,y0,x1,y1, **kw): ax.plot([x0,x1],[y0,y1], **kw)

# Geometria
L_TOE = 10.0; B = 20.0; L_TOP = 20.0; HT = 15.0; HB = 5.0
X0 = 20.0  # offset (geometria Slide2 empieza en x=20)
# Slide2 geom: A(20,20) B(70,20) C(70,35) D(50,35) E(30,25) F(20,25)
hline(20, 70, 20, color='k', lw=2)    # base
vline(70, 20, 35, color='k', lw=2)    # der
hline(50, 70, 35, color='k', lw=2)    # corona
line(50, 35, 30, 25, color='#c9302c', lw=2.5)  # talud
hline(20, 30, 25, color='k', lw=2)    # pie hz
vline(20, 20, 25, color='k', lw=2)    # izq

# Anotaciones de BC
ax.annotate("u$_x$=u$_y$=0 (base fija)",
            xy=(45, 20), xytext=(45, 18.5),
            ha='center', fontsize=10, color='#0a1f3d')
ax.annotate("u$_x$=0", xy=(20, 22.5), xytext=(18.5, 22.5),
            ha='center', fontsize=9, color='#0a1f3d', rotation=90)
ax.annotate("u$_x$=0", xy=(70, 27.5), xytext=(71.5, 27.5),
            ha='center', fontsize=9, color='#0a1f3d', rotation=90)

# Vector gravedad
ax.annotate("", xy=(25, 31), xytext=(25, 34),
            arrowprops=dict(arrowstyle="->", color='#d4af37', lw=2))
ax.text(25.7, 32.5, "g", fontsize=11, color='#d4af37', fontweight='bold')

# H del talud
ax.text(50.5, 30, "H = 10 m", fontsize=10, ha='left', fontweight='bold')
ax.annotate("", xy=(50.3, 35), xytext=(50.3, 25),
            arrowprops=dict(arrowstyle="<->", color='k', lw=1))

# Etiqueta del talud
ax.text(43, 28, "1V : 2H\n(26.6°)", fontsize=9, ha='left',
        color='#c9302c', fontweight='bold')

# Material
material_text = (
    "$\\bf{Material\\ Mohr-Coulomb}$\n"
    "E = 50 MPa\n"
    "$\\nu$ = 0.30\n"
    "$\\gamma$ = 20 kN/m$^3$\n"
    "c' = 3 kPa\n"
    "$\\varphi$' = 19.6°"
)
ax.text(21, 34.5, material_text, fontsize=8.5, va='top',
        bbox=dict(boxstyle='round', facecolor='#fff7d6',
                  edgecolor='#d4af37', lw=1.2))

# SRF
srf_text = (
    "$\\bf{SRF\\ Code\\ Aster}$\n"
    "c$_F$ = c'/F\n"
    "tan$\\varphi_F$ = tan$\\varphi$'/F\n"
    "F = 0.8 ... 1.10\n"
    "$\\bf{FS = 1.09}$\n"
    "(Slide2: $\\approx$ 1.0)"
)
ax.text(58, 28, srf_text, fontsize=8.5, va='top',
        bbox=dict(boxstyle='round', facecolor='#e8f0ff',
                  edgecolor='#0a1f3d', lw=1.2))

ax.set_xlim(16, 76)
ax.set_ylim(17, 38)
ax.set_aspect('equal')
ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]")
ax.set_title("Slide2/RS2 Benchmark - SRF Code Aster 13.4 (Mohr-Coulomb) - FS = 1.09",
             fontsize=12, fontweight='bold')
ax.grid(alpha=0.2)

fig.tight_layout()
out = os.path.join(CASE, "fig_setup.png")
fig.savefig(out, dpi=150)
print(f"[OK] {out}")
