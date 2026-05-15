#!/bin/bash
# Genera los 5 .export uno por estrategia.
DIR="/Users/felipeuribe/claudeCode/srf-agent/examples/susana_strategies"
for S in s1_rech_lineaire s2_pilotage s3_grot_gdep s4_dyna_relax s5_baseline_long; do
  cat > "$DIR/$S.export" <<EOF
P actions make_etude
P mode interactif
P version stable
P time_limit 3600
P memory_limit 4096
P ncpus 2
P mpi_nbcpu 1
P mpi_nbnoeud 1
P consbtc oui
P soumbtc oui

A memjeveux 512.0
A tpmax 3600

F comm /work/${S}.comm D 1
F unv  /work/susana.unv D 19
F mess /work/${S}.mess R 6
F resu /work/${S}.rmed R 81
EOF
  echo "  [OK] $S.export"
done
