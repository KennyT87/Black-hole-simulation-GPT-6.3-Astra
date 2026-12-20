#!/bin/bash
# Build from source once in a new directory. Never replace the executable
# or the density grid for an ongoing set of checkpoints.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE
if [[ -f resume.json || -e picture.rgb ]]; then
    echo "Preserving the current render. Use bash render.sh to continue it."
    exit 1
fi
for unit in sky seed render letters checks trace calibration; do
    bash compile "$unit"
done
./sky
./seed | tee count.txt
