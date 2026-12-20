"""Inspect every raw frame before encoding. Sample a 1/4-width lattice per frame.
Select full-resolution comparisons in compare.py. This test tracks the render's
highlights and continuity, not radiometric accuracy or temporal perceptual quality.
"""
from pathlib import Path
import numpy as np
import json
import sys
n=int(sys.argv[1]) if len(sys.argv)>1 else 2040
record=json.loads(Path('resume.json').read_text())
assert 0<n<=record['next']<=2040
f=Path('picture.rgb')
framebytes=1920*1080*3
assert f.stat().st_size>=framebytes*n
x=np.memmap(f,'u1','r',shape=(n,1080,1920,3))
means=[];clips=[];whites=[];deltas=[]
last=None
for i in range(n):
    v=np.ascontiguousarray(x[i,2::4,2::4])
    v16=v.astype('i2')
    means.append(v.mean())
    clips.append(np.count_nonzero(v==255)/v.size)
    whites.append((v.min(axis=2)>=250).mean())
    if last is not None:deltas.append(abs(v16-last).mean())
    last=v16
v=np.array(means)
deltas=np.array(deltas)
print(f'Pre-encode RGB, {n} frames, regular 480 x 270 sample per frame.')
print('Mean fraction of channels at code 255 %.6g, peak %.6g at frame %d.'%(np.mean(clips),max(clips),np.argmax(clips)))
print('Mean fraction of samples with RGB all >=250 %.6g, peak %.6g at frame %d.'%(np.mean(whites),max(whites),np.argmax(whites)))
print('Mean absolute RGB change in 8-bit codes between neighboring frames, by timestamp.')
print(' Film seconds    mean     median   maximum    start of peak pair')
for a,b in [(0,8),(8,20),(20,35),(35,46),(46,55),(55,60),(60,66),(66,68)]:
    w=deltas[a*30:b*30]
    if len(w):
        print(f'{a:3d} – {b:2d}      {w.mean():8.4f}  {np.median(w):8.4f}  {w.max():8.4f}   {w.argmax()+a*30:5d}')
print('Frame pairs with mean change <0.1 code values',np.nonzero(deltas<.1)[0].tolist())
print('No per-frame luminance matching or optical flow. Motion and changing exposure also contribute.')
if n==2040:
    assert f.stat().st_size==framebytes*n
    print('Last 16 mean RGB levels',v[-16:].round(3))
    assert np.max(v[2032:])<1.01
    print('Raw master size',f.stat().st_size,'bytes.')

