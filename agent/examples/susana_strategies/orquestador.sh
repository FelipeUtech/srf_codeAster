#!/bin/bash
# Orquestador secuencial: corre las 5 estrategias en serie y postprocesa.
#
# Estrategias:
#   S1 RECH_LINEAIRE      - linea de busqueda Newton
#   S2 PILOTAGE           - control desplazamiento (arc-length)
#   S3 GROT_GDEP          - grandes deformaciones
#   S4 DYNA_NON_LINE      - dinamica con damping Rayleigh
#   S5 BASELINE_LONG      - estatico con sub-particion agresiva
#
# Cada una produce: SX.mess, SX.rmed, SX_status.txt, SX_run.log
# Postproceso genera: SX_fig_deformada.png para cada una
# Comparativa final: fig_comparativa_5_estrategias.png + REPORTE_ESTRATEGIAS.md
#
set -e
DIR="/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
SCRIPTS="/Users/felipeuribe/claudeCode/srf-agent/scripts"
IMG="renumics/code-aster:latest"

echo "============================================================"
echo "  ORQUESTADOR DE 5 ESTRATEGIAS - Talud Susana"
echo "  Iniciando: $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================"

cd "$DIR"

STRATEGIES=(
  "s1_rech_lineaire"
  "s2_pilotage"
  "s3_grot_gdep"
  "s4_dyna_relax"
  "s5_baseline_long"
)

NAMES=(
  "S1 RECH_LINEAIRE - linea de busqueda Newton"
  "S2 PILOTAGE - control de desplazamiento (arc-length)"
  "S3 GROT_GDEP - grandes deformaciones + rotaciones"
  "S4 DYNA_NON_LINE - dinamica con damping Rayleigh"
  "S5 BASELINE_LONG - estatico con sub-particion agresiva"
)

# Indice de resultados
SUMMARY="$DIR/SUMMARY.txt"
echo "# Resumen de las 5 estrategias" > "$SUMMARY"
echo "# Iniciado: $(date '+%Y-%m-%d %H:%M:%S')" >> "$SUMMARY"
echo "" >> "$SUMMARY"
printf "%-25s %-12s %-12s %-12s\n" "Estrategia" "Status" "u_max[mm]" "Tiempo[s]" >> "$SUMMARY"

for i in "${!STRATEGIES[@]}"; do
  S="${STRATEGIES[$i]}"
  NAME="${NAMES[$i]}"
  echo ""
  echo "============================================================"
  echo "  [$((i+1))/5] $NAME"
  echo "  Iniciada: $(date '+%H:%M:%S')"
  echo "============================================================"

  T_START=$(date +%s)

  # Limpiar resultados previos
  rm -f "$DIR/$S.mess" "$DIR/$S.rmed" "$DIR/$S.log" 2>/dev/null

  # Correr Code Aster en Docker
  STATUS="OK"
  if docker run --rm --platform linux/amd64 \
      -v "$DIR":/work -w /work \
      "$IMG" \
      bash -lc "export PATH=/opt/salome/V2016/tools/Code_aster_frontend-20160/bin:\$PATH; as_run /work/${S}.export" \
      > "$DIR/${S}_run.log" 2>&1; then
      STATUS="OK"
  else
      STATUS="FAIL"
  fi

  T_END=$(date +%s)
  T_ELAPSED=$((T_END - T_START))

  # Verificar si .rmed se creo
  if [ -f "$DIR/$S.rmed" ]; then
    echo "  [OK] $S terminado en ${T_ELAPSED}s, .rmed = $(ls -la "$DIR/$S.rmed" | awk '{print $5}') bytes"
    # Postproceso individual: malla deformada
    python3 "$SCRIPTS/plot_estrategia.py" "$DIR/$S.rmed" --out "$DIR/${S}_deformada.png" --name "$NAME" 2>&1 | tail -3
    UMAX=$(grep -oE "u_max = [0-9.]+ mm" "$DIR/${S}_run.log" | tail -1 | grep -oE "[0-9.]+" | head -1)
    UMAX=${UMAX:-"-"}
  else
    echo "  [FAIL] $S - no se genero .rmed"
    STATUS="FAIL"
    UMAX="-"
  fi

  printf "%-25s %-12s %-12s %-12s\n" "$S" "$STATUS" "$UMAX" "${T_ELAPSED}s" >> "$SUMMARY"
done

echo ""
echo "============================================================"
echo "  Generando comparativa final..."
echo "============================================================"

# Comparativa de las 5
python3 "$SCRIPTS/plot_comparativa_5.py" "$DIR" 2>&1 | tail -5

echo ""
echo "============================================================"
echo "  TERMINADO: $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================"
cat "$SUMMARY"
