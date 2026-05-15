# SRF Code Aster Agent

Pipeline automatizado de análisis de estabilidad de taludes 2D por
**Strength Reduction Factor** (SRF / c-φ reduction) en **Code Aster 13.4**,
a partir de:

- 📐 **DXF** con la geometría de la sección (estratos como polylines/hatch)
- 📊 **Excel** con las propiedades geomecánicas por horizonte

## Flujo de trabajo

```
DXF + Excel  ─►  Parser DXF  ─►  4 polígonos por estrato
                 Parser Excel ─►  4 materiales (c, φ, γ, E, ν, ψ)
                                  │
                       Mallador gmsh (multi-estrato)
                                  │
                       Generador .comm (N materiales)
                                  │
                       as_run Docker (renumics/code-aster)
                                  │
                       Postproceso (FS + dashboard + vectores)
```

## Convenciones de archivos

### DXF

Soportadas dos convenciones:

**A) HATCH por estrato** (preferida, usada en proyectos UTECH):
- Cada estrato es un HATCH con boundary cerrado en un LAYER llamado `ESTRATO_<NOM>`
- Ej: `ESTRATO_I`, `ESTRATO_IV`, `ESTRATO_V`, `ESTRATO_VI`

**B) LWPOLYLINE cerrada por estrato**:
- Una polyline cerrada por capa en `ESTRATO_<NOM>`

Layers opcionales reconocidas:
- `CONTORNO` — bordes individuales (informativo, no se usa en la malla)
- `TERRENO` — línea de superficie (se usa para identificar el borde superior)
- `ETIQUETAS`, `TITULO`, etc. — ignoradas

### Excel

Hoja **"Propiedades por horizonte"** con columnas:

| Horizonte | Nombre | Descripción | γ (kN/m³) | c' (kPa) | φ' (°) | ψ (°) | E (MPa) | ν |
|---|---|---|---|---|---|---|---|---|
| VI | Suelo residual | ... | 18 | 25 | 25 | 0 | 20 | 0.3 |
| V | Roca meteorizada | ... | 19 | 30 | 32 | 0 | 50 | 0.3 |
| ... | | | | | | | | |

**Bedrock elástico**: si `c=0 y φ=0`, el agente lo trata como `RELATION='ELAS'`
(no reducible por SRF).

Hojas opcionales:
- `Geometría sección` — abscisas, cotas, contactos
- `Notas técnicas` — comentarios

## Uso

```bash
python3 scripts/run_srf_agent.py \
    --dxf  proyecto/seccion_A.dxf \
    --xlsx proyecto/propiedades.xlsx \
    --out  ./resultados/seccion_A \
    --case-name miproyecto \
    --f-list "1.0,1.2,1.4,1.6,1.8,2.0" \
    --lc-near 1.5 --lc-far 4.0
```

**Flags útiles:**
- `--non-associated` — ANGDIL=0 (Mohr-Coulomb no asociado, FS más bajo)
- `--no-run` — solo genera archivos, no ejecuta Docker
- `--lc-near` / `--lc-far` — tamaño de elemento (m)

## Salida

```
resultados/seccion_A/
├── seccion.med           # malla MED
├── seccion.unv           # malla I-DEAS (para Aster 13.4)
├── seccion.vtk           # malla VTK (para inspección)
├── srf_seccion.comm      # script Code Aster
├── srf_seccion.export    # perfil as_run
├── run_srf.sh            # wrapper Docker
├── srf_seccion.mess      # log Aster
├── srf_results.txt       # tabla F vs u_max
└── fig_curva_FS.png      # postproceso (opcional)
```

## Caso ejemplo: Susana (Maceo, CEMEX)

```bash
python3 scripts/run_srf_agent.py \
    --dxf  examples/seccion_A_susana.dxf \
    --xlsx examples/seccion_A_propiedades.xlsx \
    --out  examples/susana_run \
    --case-name susana
```

Sección 161 × 62 m con 4 estratos Dearman (VI/V/IV/I).

## Scripts

| Script | Rol |
|---|---|
| `parse_dxf.py` | DXF → dict{estratos: shapely.Polygon} |
| `parse_excel.py` | Excel → list of dicts con c, φ, γ, E, ν, ψ |
| `build_mesh.py` | Polígonos → malla gmsh (.med, .unv) |
| `build_comm.py` | Propiedades → Code Aster .comm con N MC + ELAS |
| `run_srf_agent.py` | Driver end-to-end |
| `plot_mesh.py` | Visualización de malla |

## Estrategias post-FS

Cuando se quiere ir **más allá de FS** (capturar la fluencia plástica desarrollada
con un "valle" real en la curva de convergencia), el agente incluye 6 estrategias:

| ID | Estrategia | Modelo | Convergencia post-pico |
|---|---|---|---|
| S1 | `RECH_LINEAIRE` con CORDE | MC nativo | apenas inicia falla |
| S2 | `PILOTAGE` por DOF crítico | MC nativo | un punto controla |
| S3 | `PETIT_REAC` con sub-incremento | MC nativo | similar a S1 |
| S4 | `DYNA_NON_LINE` con Rayleigh damping | MC nativo | mejor pero limitada |
| S5 | Baseline estático estándar | MC nativo | falla cerca de FS |
| **S6** | **`DRUCK_PRAGER` ECROUISSAGE='PARABOLIQUE'** | **DP softening** | **fluencia sostenida ✓** |

**S6 DP_PARABOLIC** (la más efectiva): convierte MC → DP por plane-strain match
(Vermeer), y añade reblandecimiento parabólico (SY_ULTM = 0.70·SY al alcanzar
P_ULTM = 5% deformación plástica equivalente). Aster soporta esto nativamente
sin recompilar. Ver `PIPELINE_COLAPSO.md` y `examples/susana_strategies/`
para implementación y validación.

```python
# Conversión MC → DP (plane-strain match)
α_DP  = 3·tan(φ_red) / √(9 + 12·tan²(φ_red))
SY_DP = 3·c_red       / √(9 + 12·tan²(φ_red))
```

Resultado en Susana CEMEX con F=2.0: u_max=159.8mm, γ_max=4.05%, P_plas=2.41%
(corrida 25 s, convergencia limpia).

## Dependencias

```bash
pip3 install ezdxf openpyxl shapely gmsh meshio h5py numpy matplotlib scipy
docker pull renumics/code-aster:latest
```

## Validación

Este pipeline está validado contra el benchmark **Slide2/RS2 Chapter 1**
(Rocscience). Ver `srf_codeaster/` para el caso homogéneo con FS=0.995
(diferencia <1% vs Spencer/GLE=0.986).
