#!/bin/bash
set -euo pipefail
ffmpeg -v error -y -i score.wav -map 0:a:0 -c:a flac -sample_fmt s32 -compression_level 8 -metadata title="The Weight of a Second" -metadata album="Lightfall IV" Lightfall_IV_Score.flac
