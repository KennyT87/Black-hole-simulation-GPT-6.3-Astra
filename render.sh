#!/bin/bash
# Run in a freshly extracted directory, or run again to resume. Each block
# of 60 completed frames has a durable boundary in resume.json.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_WAIT_POLICY=PASSIVE OPENBLAS_NUM_THREADS=1
if [[ ! -f resume.json ]]; then
    if [[ ! -x render || ! -s stars.raw || ! -s volume.bin ]]; then bash prepare.sh; fi
    bash benchmark.sh 2>&1 | tee benchmarks.txt
fi
python checkpoint.py | tee -a progress.log
python master_check.py | tee master_check.txt
if [[ ! -x letters ]]; then bash compile letters; fi
python panels.py
python score.py | tee score.log
bash audio.sh
bash quickcheck.sh
python plate.py
bash finish.sh
bash verify.sh
