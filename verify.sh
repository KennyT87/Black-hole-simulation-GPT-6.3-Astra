#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
{
    python verify.py Lightfall_IV.mp4
    python verify.py Lightfall_IV_Physics.mp4
    python verify_audio.py
} | tee verification.txt
sha256sum Lightfall_IV.mp4 Lightfall_IV_Physics.mp4 Lightfall_IV_Score.flac Lightfall_IV_Trace.png > media_sha256.txt
