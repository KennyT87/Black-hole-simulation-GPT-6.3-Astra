#!/bin/bash
set -euo pipefail
export OMP_WAIT_POLICY=PASSIVE
test "$(stat -c %s picture.rgb)" = "12690432000"
do_film() {
 # FFmpeg receives finished RGB24 frames at 30 fps plus the separately synthesized
 # score.wav. The scale filter sets BT.709 color conversion and limited-range
 # 4:2:0 without resizing the picture. libx264 compresses video, AAC compresses
 # audio and MP4 carries both streams. faststart places metadata first for
 # streaming.
 ffmpeg -y -hide_banner -loglevel warning -f rawvideo -pixel_format rgb24 -framerate 30 -video_size 1920x1080 -i - -i score.wav \
    -map 0:v:0 -map 1:a:0 -vf "scale=out_color_matrix=bt709:out_range=tv:flags=accurate_rnd+full_chroma_int,format=yuv420p" \
    -c:v libx264 -preset medium -threads 8 -crf 15.75 -profile:v high -level:v 4.2 -x264-params "keyint=60:aq-mode=3:aq-strength=0.82" \
    -color_primaries bt709 -colorspace bt709 -color_trc bt709 -c:a aac -b:a 288k -ar 48000 -movflags +faststart \
    -metadata title="$2" -metadata comment="5,242,880 orbiting clouds around a million-solar-mass black hole. Original score The Weight of a Second." "$1"
}

# For the educational cut, letters reads picture.rgb and overlays the math. For
# the clean cut, send the original bytes straight to the same encoder.
do_film Lightfall_IV.mp4 "Lightfall IV — Kerr" <picture.rgb
./letters | do_film Lightfall_IV_Physics.mp4 "Lightfall IV — The physics of Kerr"
bash tag.sh
