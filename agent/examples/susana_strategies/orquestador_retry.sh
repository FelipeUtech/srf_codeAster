#!/bin/bash
# Retry de las 3 estrategias fallidas: S2, S3, S4
set -e
DIR="/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
SCRIPTS="/Users/felipeuribe/claudeCode/srf-agent/scripts"
IMG="renumics/code-aster:latest"

echo "============================================================"
echo "  RETRY S2 PILOTAGE, S3 PETIT_REAC, S4 DYNA_NON_LINE"
echo "  Iniciando: $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================"

cd "$DIR"

STRATEGIES=(
  "s2_pilotage:S2 PILOTAGE"
  "s3_grot_gdep:S3 PETIT_REAC"
  "s4_dyna_relax:S4 DYNA_NON_LINE"
)

for SPEC in "${STRATEGIES[@]}"; do
  S="${SPEC%%:*}"
  NAME="${SPEC##*:}"
  echo ""
  echo "============================================================"
  echo "  $NAME ($S)"
  echo "  Iniciada: $(date '+%H:%M:%S')"
  echo "============================================================"

  T_START=$(date +%s)
  rm -f "$DIR/$S.mess" "$DIR/$S.rmed" 2>/dev/null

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

  if [ -f "$DIR/$S.rmed" ]; then
    echo "  [OK] $S terminado en ${T_ELAPSED}s"
    python3 "$SCRIPTS/plot_estrategia.py" "$DIR/$S.rmed" --out "$DIR/${S}_deformada.png" --name "$NAME" 2>&1 | tail -3
  else
    echo "  [FAIL] $S - no .rmed en ${T_ELAPSED}s"
    grep -nE "<F>_|<S>_|<E>_|Etape|Mot-cl|EXCEPTION" "$DIR/$S.mess" 2>/dev/null | grep -v "PESANT\|MODELI\|GROUP\|VERIF\|PROL\|PHEN" | tail -5
  fi
done

echo ""
echo "============================================================"
echo "  Re-generando comparativa final..."
echo "============================================================"
python3 "$SCRIPTS/plot_comparativa_5.py" "$DIR" 2>&1 | tail -5

echo ""
echo "============================================================"
echo "  TERMINADO: $(date '+%Y-%m-%d %H:%M:%S')"
echo "============================================================"
