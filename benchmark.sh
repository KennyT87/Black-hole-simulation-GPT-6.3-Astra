#!/bin/bash
set -euo pipefail
export OMP_WAIT_POLICY=PASSIVE
for i in 60 410 855 1500 1584 1960 2026; do
    ./render "$i" "$i" 1080
done
