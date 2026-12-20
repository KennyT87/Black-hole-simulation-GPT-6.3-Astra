#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE
if [[ ! -x render || ! -s stars.raw || ! -s volume.bin ]]; then bash prepare.sh; fi
n=${1:-60}
# Height must be a positive multiple of 72, at least 144. PPM, no overlays.
./render "$n" "$n" "${2:-1080}"
