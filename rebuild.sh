#!/bin/bash
# Take no caches, compiled files, raw movie or old images into the rebuild.
# Hash the newly generated files and compare the seven full-resolution frames.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1
out=${1:-rebuild}
mkdir "$out"
cp *.cpp *.h *.py *.sh compile "$out/"
(
    cd "$out"
    bash prepare.sh
    bash benchmark.sh
    sha256sum stars.raw particles.bin volume.bin
)
for f in particles.bin stars.raw volume.bin; do cmp "$f" "$out/$f"; done
python compare.py "$out" | tee comparison.txt
