#!/bin/bash
set -e
CASE_DIR="/Users/felipeuribe/claudeCode/srf_codeaster"
IMAGE="renumics/code-aster:latest"

docker run --rm --platform linux/amd64 \
    -v "$CASE_DIR":/work \
    -w /work \
    "$IMAGE" \
    bash -lc "
        export PATH=/opt/salome/V2016/tools/Code_aster_frontend-20160/bin:\$PATH
        as_run /work/srf_estado_FS.export
    " 2>&1 | tee "$CASE_DIR/srf_estado_run.log"

echo "Outputs:"
ls -la "$CASE_DIR"/srf_*F*.rmed 2>/dev/null || true
