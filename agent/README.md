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

## Dependencias

```bash
pip3 install ezdxf openpyxl shapely gmsh meshio h5py numpy matplotlib scipy
docker pull renumics/code-aster:latest
```

## Validación

Este pipeline está validado contra el benchmark **Slide2/RS2 Chapter 1**
(Rocscience). Ver `srf_codeaster/` para el caso homogéneo con FS=0.995
(diferencia <1% vs Spencer/GLE=0.986).
