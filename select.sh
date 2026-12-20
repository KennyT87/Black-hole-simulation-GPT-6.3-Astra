#!/bin/bash
# Optional reproduction of how the initial pixel guesses for the annotated
# plate were obtained. The actual solver in trace.cpp uses only three seeds.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1 LC_ALL=C
bash compile atlas
bash compile search3
./atlas 350 1
python find3.py >starts.dat
./search3 <starts.dat | sort -nr >candidates.dat
head -n 6 candidates.dat
