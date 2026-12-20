"""Compare freshly rendered PPM frames to the clean MP4 and optional uncompressed stream."""
import hashlib
import math
from pathlib import Path
import subprocess as sp
import sys
import numpy as np
W,H=1920,1080
frames=[60,410,855,1500,1584,1960,2026]
stills=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
movie=Path(sys.argv[2]) if len(sys.argv)>2 else Path('Lightfall_IV.mp4')
def pixels(i):
    with (stills/f'check{i:04d}.ppm').open('rb') as f:
        assert f.readline()==b'P6\n'
        assert f.readline()==b'1920 1080\n'
        assert f.readline()==b'255\n'
        return f.read()
source=Path('picture.rgb')
print("SHA256 of RGB24 frames regenerated from source")
for i in frames:
    data=pixels(i)
    print(f"{i:04d}  {hashlib.sha256(data).hexdigest()}")
    if source.exists():
        with source.open('rb') as f:
            f.seek(i*W*H*3)
            assert f.read(W*H*3)==data, f"Frame {i} differs from picture.rgb"
if source.exists():
    print("All seven rerenders match the uncompressed movie frames byte for byte.")
if movie.exists():
    # H.264 with 4:2:0 and a limited-range YUV matrix is lossy. Compare decoded
    # images in RGB with a mean absolute error and a per-channel peak SNR.
    sel='+'.join(f'eq(n\\,{n})' for n in frames)
    filters=(f'select={sel},scale=in_color_matrix=bt709:in_range=tv:out_range=full:'
             'flags=accurate_rnd+full_chroma_int,format=rgb24')
    out=sp.check_output(['ffmpeg','-v','error','-i',str(movie),'-an','-vf',filters,
                         '-frames:v',str(len(frames)),'-fps_mode','passthrough',
                         '-pix_fmt','rgb24','-f','rawvideo','-'])
    decoded=np.frombuffer(out,np.uint8).reshape(len(frames),H,W,3)
    print("Regenerated still vs decoded clean movie")
    print("Frame   center (s)    RGB MAE (0-255)  PSNR (dB)")
    for i,img in zip(frames,decoded):
        rgb=np.frombuffer(pixels(i),np.uint8).reshape(H,W,3)
        error=rgb.astype(np.float32)-img
        mae=float(np.abs(error).mean(dtype=np.float64))
        mse=float(np.square(error).mean(dtype=np.float64))
        psnr=10*math.log10(255**2/mse) if mse else math.inf
        print(f"{i:5}   {(i+.5)/30:10.4f}    {mae:14.5f}   {psnr:8.3f}")
        assert mae<5
