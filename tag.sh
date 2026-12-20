#!/bin/bash
# Some ffmpeg/libx264 builds propagate unspecified raw RGB tags even with the
# 709 matrix already selected. Write the H.264 VUI and MP4 tags explicitly.
# This is a lossless remux. Neither the picture nor the sound is re-encoded.
set -euo pipefail
for f in Lightfall_IV.mp4 Lightfall_IV_Physics.mp4; do
    tmp="${f%.mp4}.tagged.mp4"
    ffmpeg -y -v error -i "$f" -map 0:v:0 -map 0:a:0 -map_metadata 0 -c copy \
        -bsf:v h264_metadata=colour_primaries=1:transfer_characteristics=1:matrix_coefficients=1:video_full_range_flag=0 \
        -color_range tv -colorspace bt709 -color_trc bt709 -color_primaries bt709 \
        -movflags +faststart+write_colr "$tmp"
    ffprobe -v error -select_streams v -show_entries stream=color_space,color_transfer,color_primaries,color_range -of csv=p=0 "$tmp" | grep -Fx 'tv,bt709,bt709,bt709'
    mv "$tmp" "$f"
done
