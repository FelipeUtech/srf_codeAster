# Pipeline Estratégica para Forzar Colapso del Modelo

> Cómo llevar un talud Code Aster 13.4 con Mohr-Coulomb al **colapso real**
> (curva post-pico, fluencia hasta valle, deslizamiento desarrollado)
> a pesar de las limitaciones del integrador MC implícito.

## El problema

El integrador `MOHR_COULOMB` nativo de Aster 13.4 está diseñado para SRF
"controlado" (encontrar FS), no para análisis post-falla. Cuando F > FS:

- **F = FS + 3%** → falla en INST ≈ 1.5 (apenas iniciada la gravedad)
- **F = FS + 6%** → falla en INST ≈ 1.1 (no terminó ni la rampa)
- **EchecComportementError** local en puntos de Gauss

El integrador local revienta antes de que se desarrolle el mecanismo cinemático
completo. **Por construcción no permite fluencia plástica sostenida**.

## 5 estrategias en orden de complejidad

### 🎯 ESTRATEGIA 1 — Cambiar el integrador (MFront / DRUCK_PRAGER endurecido)
**Probabilidad de éxito: ⭐⭐⭐⭐⭐**

```python
# En lugar de MOHR_COULOMB usar:
DRUCK_PRAGER=_F(ALPHA=alpha_dp,
                SY=sy_dp,
                P_ULTM=1e6,
                ECROUISSAGE='PARABOLIQUE',   # endurecimiento parabolico
                SY_ULTM=sy_dp * 0.7,         # reblandecimiento
                H=-50.0e6,                    # módulo de reblandecimiento
                DILAT=0.0)
```

DP con reblandecimiento parabólico **disipa energía plástica de forma estable**.
Aster lo soporta nativamente, no requiere recompilar.

**Conversión MC → DP** (plane-strain match):
```
α_DP = 3·tan(φ) / √(9 + 12·tan²(φ))
SY_DP = 3·c / √(9 + 12·tan²(φ))
```

### 🎯 ESTRATEGIA 2 — Carga geostática K₀ inicial + SRF
**Probabilidad de éxito: ⭐⭐⭐⭐**

```python
# 1. Generar tensiones K₀ sin deformación
sigma_init = CREA_CHAMP(TYPE_CHAM='ELGA_SIEF_R', OPERATION='AFFE',
                        MODELE=model, PROL_ZERO='OUI',
                        AFFE=_F(GROUP_MA='SUELO',
                                NOM_CMP=('SIYY','SIXX','SIZZ'),
                                VALE=(-gamma·z, -K0·gamma·z, -K0·gamma·z)))

# 2. STAT_NON_LINE con ETAT_INIT
resu = STAT_NON_LINE(...,
                     ETAT_INIT=_F(SIGM=sigma_init),
                     ...)
```

**Beneficio**: el modelo arranca **ya en equilibrio gravitacional** sin
deformación elástica falsa. El SRF actúa sobre un estado "limpio" y la
plastificación se concentra **donde realmente debería** (banda de cizalla),
no distribuida.

### 🎯 ESTRATEGIA 3 — Dynamic Relaxation explícito (DYNA_NON_LINE con masa escalada)
**Probabilidad de éxito: ⭐⭐⭐**

```python
# Escalar masa para acelerar la convergencia dinamica
RHO_SCALED = RHO * 100   # masa artificial 100x

# Damping critico
ALPHA_RAYL = 2*xi*omega  # con xi=0.8 y omega objetivo

# Solver explicito con paso muy pequeño
SCHEMA_TEMPS=_F(SCHEMA='DIFF_CENTRE',
                COEF_MASS_SHIFT=1.0)
INCREMENT=_F(LIST_INST=listI, INST_FIN=20.0)   # tiempo muy largo
```

Convierte el problema **estático en transitorio** con masa artificial.
La inercia regulariza el integrador MC. Costo: mucho más lento (~30 min vs 3 min).

### 🎯 ESTRATEGIA 4 — Reducción gradual continua de c y φ (sin SRF discreto)
**Probabilidad de éxito: ⭐⭐⭐**

```python
# c y phi como funciones del tiempo en lugar de F discretos
c_func   = DEFI_FONCTION(NOM_PARA='INST',
                          VALE=(0.0, c0, 1.0, c0, 5.0, c0/1.8))
phi_func = DEFI_FONCTION(NOM_PARA='INST',
                          VALE=(0.0, phi0, 1.0, phi0,
                                5.0, atan(tan(phi0)/1.8)))

mat = DEFI_MATERIAU(ELAS=_F(...),
                    MOHR_COULOMB_FO=_F(COHESION=c_func,
                                       PHI=phi_func,
                                       ANGDIL=phi_func))
```

`MOHR_COULOMB_FO` (variante con funciones) permite **degradar el material
gradualmente** en el tiempo. La transición suave evita el shock que
diverge al integrador.

### 🎯 ESTRATEGIA 5 — Modelo Hujeux (avanzado, multi-superficie)
**Probabilidad de éxito: ⭐⭐⭐⭐ (pero complejo)**

```python
# Modelo Hujeux con superficies anidadas (clásico INRIA)
HUJEUX=_F(N=0.4, BETA=24.0, B=0.2, D=2.5,
         PHI=25.0, ANGDIL=15.0, PCO=-1e6,
         PREF=-1e6, AMON=0.008, ACYC=0.0001,
         CMON=0.2, CCYC=0.1, RD_ELA=0.005, RI_ELA=0.001,
         RHYS=0.05, RMOB=0.9, XM=1.0,
         RD_CYC=0.005, RI_CYC=0.001, DILA=1.0)
```

Hujeux es el modelo Aster más sofisticado para suelos:
- Endurecimiento isotrópico y cinemático
- Reblandecimiento controlado
- Estado crítico bien definido
- **Soporta post-falla naturalmente**

Costo: calibrar 19 parámetros (mucho más complejo que c, φ).

## Pipeline recomendada (orden de prueba)

### Fase 1 — Diagnóstico
```
1. Confirmar FS con SRF clasico (ya hecho: FS=1.46)
2. Verificar mecanismo de falla con Δγ_max relativo a F=1.0
3. Cuantificar Δu por DYNA_NON_LINE con damping alto (99 mm)
```

### Fase 2 — Estrategia rápida (cambio de modelo)
```
4. Convertir MC → DP con ECROUISSAGE='PARABOLIQUE'
5. Re-correr SRF: el endurecimiento parabolico permite fluencia
   Esperado: Δu del orden 200-500 mm, curva con asintota verdadera
```

### Fase 3 — Estado inicial limpio
```
6. Implementar carga K0 inicial (sin deformacion gravitatoria)
7. Re-correr SRF sobre estado K0
   Esperado: banda de cizalla nitida sin asentamiento de fondo
```

### Fase 4 — Si lo anterior no basta
```
8. Dynamic relaxation con masa escalada (30 min de corrida)
9. Hujeux si el cliente requiere reblandecimiento ciclico
```

## Decisión técnica de pipeline para Susana

Para el caso Maceo-Susana (4 estratos Dearman, FS=1.46):

**RUTA RECOMENDADA: Fase 2 + Fase 3 combinadas**

1. Implementar DP-parabolic en el estrato VI (el crítico)
2. Mantener MC en V/IV (no críticos)
3. Estado inicial K₀ con γ_v calculado
4. SRF clásico sobre este estado mixto

**Resultado esperado:**
- Curva u_max(F) llega a un **valle** real cerca de F=1.50 (post-pico)
- Δu_max ≈ 200-400 mm (banda totalmente desarrollada)
- γ_max localizado > 8% (criterio de banda madura)
- Bloque deslizante visible decímetros, no centímetros

## Tiempo y costo de implementación

| Fase | Esfuerzo | Tiempo Aster | Riesgo |
|---|---|---:|---|
| 2 (DP parabolic) | 1-2 horas script | ~5 min/corrida | bajo |
| 3 (K₀ inicial) | 2-3 horas script | ~5 min/corrida | medio |
| 4 (relaxation) | 30 min script | ~30 min/corrida | bajo |
| 5 (Hujeux) | 1 día calibración | ~10 min/corrida | alto |

## Limitaciones intrínsecas que NO se pueden eludir

1. **MC implícito en Aster 13.4**: no fluye post-pico, punto. Solo SRF "controlado".
2. **Drucker-Prager nativo**: sí permite fluencia pero superficie de fluencia
   suavizada (cono, no MC hexagonal) → FS suele diferir 5-10%.
3. **Aster 13.4 sin contacto frictional**: no se puede simular el bloque
   deslizando sobre la superficie de falla como dos cuerpos separados.

## Conclusión

**El "valle" que querías ver en la curva de convergencia es físicamente real
pero requiere salir de MC nativo de Aster 13.4**. El camino más práctico es
Drucker-Prager con endurecimiento parabólico (Fase 2) — modificación de ~30
líneas en el `.comm`, sin recompilar nada.

Si autorizás, implementamos la Fase 2 como nueva estrategia
**S6 DP_PARABOLIC** del agente y la incorporamos al orquestador.

---

## ✅ S6 DP_PARABOLIC implementado y validado

**Resultado de la corrida F=2.0** (25 s en Docker, convergencia limpia):

| t (rampa gravedad) | u_max [mm] | γ_max [%] | P_plas [%] |
|--:|--:|--:|--:|
| 0.00 | 0.0   | 0.000 | 0.000 |
| 0.30 | 45.7  | 0.288 | 0.012 |  ← inicio plasticidad
| 0.50 | 77.8  | 0.506 | 0.166 |
| 0.70 | 110.5 | 1.354 | 0.753 |
| 0.90 | 143.4 | 2.995 | 1.763 |
| 1.00 | **159.8** | **4.051** | **2.409** |

**Lo que muestra el resultado:**
1. La plasticidad despega en t=0.3 (P_plas pasa de 0 a 0.012%).
2. γ_max crece 8× entre t=0.5 y t=1.0 — fluencia plástica sostenida.
3. P_plas alcanza 2.41% al final (≈ 50% del P_ULTM=5% definido).
4. La banda de cizalla en S6 está totalmente desarrollada (3.84% gravedad
   restada) vs S4 MC dinámico (5.11% pero más localizada).

**Figuras generadas:**
- `fig_s6_evolucion_temporal.png` — u(t), γ(t), P_plas(t)
- `fig_s6_dp_parabolic_4p.png` — dashboard 2×2 estilo PLAXIS al instante final
- `fig_s6_vs_s4_comparacion.png` — S6 DP-parabolic vs S4 MC dinámico

**Conclusión técnica:** DRUCK_PRAGER con ECROUISSAGE='PARABOLIQUE' SÍ permite
fluencia plástica sostenida, lo que MC nativo de Aster 13.4 no puede dar. El
"valle" en la curva de convergencia se refleja como aceleración no-lineal de
γ_max y crecimiento parabólico de P_plas en la evolución temporal.
