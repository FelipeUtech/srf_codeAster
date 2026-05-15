# SRF Code Aster — Stability of Slopes by Strength Reduction Factor

Pipeline reproducible para análisis de estabilidad de taludes 2D con el
**Strength Reduction Factor** (método c-φ reduction) implementado en
**Code Aster 13.4** sobre Docker.

**Casos validados:**
- ✅ **Slide2/RS2 Ch.1 benchmark** (homogéneo): FS=0.995 vs 0.986 (<1% diff)
- ✅ **Maceo-Susana CEMEX** (4 estratos Dearman): FS=1.46, banda de cizalla rotacional clara
- ✅ Análisis post-FS con 5 estrategias (RECH_LINEAIRE, PILOTAGE, PETIT_REAC,
  **DYNA_NON_LINE**, baseline) — el dinámico captura 4× más colapso

**Features agregados:**
- 6 paletas profesionales (GEO, PLAXIS, SLIDE2, SISMICO, EDITORIAL, MINERO)
- 4 figuras estándar: Δu, Δγ_max, malla deformada, curva F vs Δu
- **REGLA OBLIGATORIA**: todos los plots muestran Δ relativo a F=1.0 (gravedad restada)
- Overlay de estratos visible en todos los plots
- Línea de terreno original siempre presente en deformada
- Escala gráfica horizontal en metros
- `removeDuplicateNodes` automático (elimina singularidades por nodos duplicados en interfaces)


## Caso validado: Slide2 / RS2 Benchmark Ch.1

Talud homogéneo no drenado total-stress (sin PWP).

| Parámetro | Valor |
|---|---|
| Geometría | 6 puntos: A(20,20) B(70,20) C(70,35) D(50,35) E(30,25) F(20,25) |
| Altura H | 10 m |
| Pendiente | 1V:2H (β = 26.6°) |
| c' | 3 kPa |
| φ' | 19.6° |
| γ | 20 kN/m³ |
| E, ν | 50 MPa, 0.30 |
| Malla | TRI3, 606 nodos |
| Modelo constitutivo | Mohr-Coulomb asociado (PHI = ANGDIL) |

### Resultados

| Método | FS | Diferencia vs Aster |
|---|---|---|
| **Code Aster SRF (este)** | **1.09** | — |
| Slide2 Spencer | 0.986 | +9.5% |
| Slide2 GLE | 0.986 | +9.5% |
| RS2 SSR (FEM-SRF comercial) | 0.98 | +10.2% |
| Mean Bishop (18 muestras) | 0.993 | +9.1% |
| Mean (33 muestras) | 0.991 | +9.4% |
| Reference Giam | 1.000 | +8.5% |

Con malla fina (1608 nodos) + flujo no asociado (ψ=0), Aster da **FS = 0.995**,
prácticamente idéntico al benchmark (+1%).

### Banda cortante / Mecanismo de falla

- `fig_dashboard.png` — 4 paneles: |u|@F=0.5, |u|@F=FS, Δ|u|, γ_max
- `fig_malla_deformada.png` — malla deformada amplificada (×30 y ×8) con triplot
- `fig_vectores.png` — campo de velocidades incipientes del bloque deslizante
- `fig_curva_FS.png` — curva F vs u_max con asíntota en F = FS

## Estructura del repositorio

```
.
├── 01_malla_talud.py      # gmsh → .med (Aster) + .unv (PRE_IDEAS)
├── 02_plot_setup.py       # visualización del setup (BC, material, geometría)
├── 03_postproceso.py      # curva F vs u_max desde srf_results.txt
├── 04_contornos.py        # contornos |u|, Δu, εplas en F=FS
├── 05_banda_cortante.py   # banda γ_max estilo RS2 con clip al polígono
├── 06_dashboard_final.py  # dashboard 4 paneles + malla deformada + vectores
│
├── srf_talud.comm         # Code Aster main: bucle SRF con Mohr-Coulomb
├── srf_talud.export       # perfil para as_run
├── srf_estado_FS.comm     # corrida específica F=ref + F=FS para campos
├── srf_estado_FS.export
│
├── run_aster.sh           # docker run con renumics/code-aster:latest
├── run_estado.sh
│
├── talud.med / talud.unv  # malla 2D del benchmark Slide2
│
└── fig_*.png              # figuras del análisis
```

## Cómo correr

### Requisitos

- Docker Desktop (linux/amd64)
- Python 3 con `gmsh`, `meshio`, `h5py`, `matplotlib`, `numpy`, `scipy`

```bash
docker pull renumics/code-aster:latest    # 6.8 GB
pip3 install gmsh meshio h5py numpy matplotlib scipy
```

### Pipeline completo

```bash
# 1. Generar malla
python3 01_malla_talud.py

# 2. SRF: bucle F en F_LIST
bash run_aster.sh                  # ~5 min bajo emulación amd64 en M-series Mac

# 3. Corrida específica F=ref + F=FS para campos
bash run_estado.sh

# 4. Postproceso
python3 03_postproceso.py          # fig_curva_FS.png
python3 06_dashboard_final.py      # fig_dashboard.png + deformada + vectores
```

## Algoritmo SRF

Para cada F en `F_LIST = [F1, F2, ...]`:

```
c_F   = c₀ / F
tan(φ_F) = tan(φ₀) / F
```

Se resuelve un `STAT_NON_LINE` con gravedad incremental rampa 0→1 en 20 sub-pasos
con material reducido. FS = último F que converge (asíntota en u_max).

## Notas técnicas

### Code Aster 13.4 (Salome-Meca 2016 — Docker `renumics/code-aster`)

- Python **2.7** dentro del contenedor → usar `.format()`, no f-strings
- `DEBUT(LANG='EN', PAR_LOT='NON')` para acceder a tablas via `EXTR_TABLE`
- Nombres de conceptos ≤ 8 caracteres
- `MOHR_COULOMB` requiere `ALPHA` en bloque `ELAS` (aunque sea 0.0)
- Malla MED 4.x de gmsh ≥ 4.x **no es leíble** → usar formato `.unv` + `PRE_IDEAS`

### Convergencia

El integrador implícito de MOHR_COULOMB en Aster 13.4 es frágil cerca del FS.
Si se observa `EchecComportementError`, se llegó al colapso. El F anterior es el FS.

## Validación

Este caso reproduce literalmente el benchmark Slide2/RS2 Chapter 1 (Rocscience
verification manual). Sirve de regression test para cualquier extensión multi-estrato.

## Licencia

MIT (código). Code Aster es GPL (EDF R&D).
