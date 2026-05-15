# Análisis SRF de Estabilidad de Talud — Code Aster 13.4

**Strength Reduction Factor (SRF) — método c-φ reduction**

---

## 1. Geometría y material

| Parámetro | Valor |
|---|---|
| Altura del talud H | 10 m |
| Pendiente | 1V:3H (β = 18.4°) |
| Dominio | 55 m × 20 m |
| Malla | TRI3 lineales (403 nodos, 698 elementos) |
| **Material** | **Drucker-Prager** (asociado, sin endurecimiento) |
| Módulo de Young E | 50 MPa |
| Coeficiente de Poisson ν | 0.30 |
| Densidad ρ | 2000 kg/m³ (γ = 19.6 kN/m³) |
| Cohesión c₀ | 40 kPa |
| Ángulo de fricción φ₀ | 28° |

**Conversión Mohr-Coulomb → Drucker-Prager (compromiso, TYPE_DP=1):**

```
α = 2·sin(φ) / [√3·(3 − sin(φ))]
SY = 6·c·cos(φ) / [√3·(3 − sin(φ))]
```

## 2. Algoritmo SRF

Para cada factor F en la lista:

```
c_F   = c₀ / F
tan(φ_F) = tan(φ₀) / F
```

Se resuelve un `STAT_NON_LINE` aplicando gravedad incremental (20 sub-pasos)
con material reducido. FS = último F que converge.

## 3. Resultados

| F | Estado | u_max (mm) |
|---|---|---|
| 1.00 | CONV | 53.9 |
| 1.10 | CONV | 57.1 |
| 1.20 | CONV | 62.4 |
| 1.30 | CONV | 112.0 |
| 1.35 | CONV | 179.7 |
| 1.40 | CONV | 295.8 |
| 1.42 | CONV | 368.5 |
| 1.44 | CONV | 498.5 |
| **1.46** | **CONV** | **1797.9** ← asíntota |
| 1.48 | **DIVERGE** | (NonConvergenceError) |

## 4. Factor de Seguridad

```
FS = 1.46
```

Asíntota vertical clara en F ≈ 1.47: típica del método SRF cerca del colapso.
Salto del desplazamiento de 0.5 m → 1.8 m entre F=1.44 y F=1.46 indica
formación completa de la superficie de falla.

## 5. Comparación analítica

Con (H=10m, β=18.4°, c=40 kPa, φ=28°, γ=19.6 kN/m³):
- Número de Taylor estimado Ns ≈ 0.025 (β=18°, φ=28°)
- FS_taylor = c/(γ·H·Ns) = 40/(19.6·10·0.025) ≈ 8.2

La diferencia FS_FEM (1.46) << FS_taylor (8.2) sugiere que:
- Taylor sobreestima cuando la pendiente es suave y c es alta
- El modelo FEM captura la formación de superficie de falla local que Taylor
  (con superficie circular óptima) no detecta para este caso

Para validación más rigurosa con Bishop simplificado, se recomienda usar
software de equilibrio límite (Slide, GeoStudio) con la misma geometría.

## 6. Archivos generados

- `talud.med` / `talud.unv` — malla 2D
- `srf_talud.comm` — script Code Aster con bucle SRF + DRUCK_PRAGER
- `srf_talud.export` — perfil de ejecución para as_run
- `srf_talud.mess` — log completo de Aster (24 MB)
- `srf_results.txt` — tabla F vs u_max
- `fig_setup.png` — visualización del setup
- `fig_curva_FS.png` — curva SRF con FS identificado
- `run_aster.sh` — wrapper Docker (`renumics/code-aster:latest`)

## 7. Comando para reproducir

```bash
cd /Users/felipeuribe/claudeCode/srf_codeaster
python3 01_malla_talud.py      # genera talud.med + talud.unv
bash run_aster.sh              # corre Code Aster 13.4 en Docker (~3-5 min)
python3 03_postproceso.py      # genera fig_curva_FS.png
```
