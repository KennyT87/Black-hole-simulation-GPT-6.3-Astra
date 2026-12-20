#!/bin/bash
# Independent checks. No full-size image or audio synthesis is needed.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1
if [[ ! -s particles.bin || ! -s volume.bin ]]; then
    if [[ -f resume.json || -e picture.rgb ]]; then
        echo "Render cache missing. Rebuild in another directory and compare saved hashes."
        exit 1
    fi
    bash compile seed
    ./seed | tee count.txt
fi
for name in checks trace calibration visibility; do bash compile "$name"; done
./checks | tee checks.txt
python audit.py | tee audit.txt
./calibration | tee calibration.txt
./trace | tee trace.csv
./visibility | tee visibility.txt
python independent.py | tee independent.txt
python one_ray.py | tee one_ray.txt
