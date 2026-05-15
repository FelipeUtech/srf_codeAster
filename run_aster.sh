#!/bin/bash
# Wrapper para ejecutar Code Aster 13.4 (Salome-Meca 2016) en Docker.
set -e

CASE_DIR="/Users/felipeuribe/claudeCode/srf_codeaster"
IMAGE="renumics/code-aster:latest"

echo "[run_aster] Caso: $CASE_DIR"
echo "[run_aster] Imagen: $IMAGE"

# La imagen es linux/amd64; Mac arm64 ejecuta con emulacion rosetta/qemu
docker run --rm --platform linux/amd64 \
    -v "$CASE_DIR":/work \
    -w /work \
    "$IMAGE" \
    bash -lc "
        source /opt/salome/V2016/tools/Code_aster_frontend-20160/etc/codeaster/profile.sh 2>/dev/null || true
        export PATH=/opt/salome/V2016/tools/Code_aster_frontend-20160/bin:\$PATH
        as_run --version | head -3
        echo '------ INICIO as_run ------'
        as_run /work/srf_talud.export
        echo '------ FIN as_run ------'
    " 2>&1 | tee "$CASE_DIR/srf_run.log"

echo ""
echo "[run_aster] Listo. Outputs:"
ls -la "$CASE_DIR"/srf_talud*.rmed 2>/dev/null || echo "  (sin .rmed)"
ls -la "$CASE_DIR"/srf_talud.mess  2>/dev/null || echo "  (sin .mess)"
