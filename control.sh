#!/bin/bash
# Keep the heavily attenuated example separate from the figure's source data.
set -euo pipefail
cd "$(dirname "$0")"
p=$PWD
out=$(mktemp -d)
trap 'rm -f "$out/volume.bin" "$out/particles.bin" "$out/trace.csv"; rmdir "$out"' EXIT
cd "$out"
ln -s "$p/particles.bin" .
ln -s "$p/volume.bin" .
"$p/trace" control > trace.csv
cat trace.csv
"$p/visibility"
OPENBLAS_NUM_THREADS=1 python "$p/independent.py"
