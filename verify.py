"""Decode the finished film, verify stream metadata, presentation times and audio."""
import json
import subprocess as sp
from fractions import Fraction
import numpy as np
import sys
src=sys.argv[1] if len(sys.argv)>1 else 'Lightfall_IV.mp4'
print(src,flush=True)
def probe(*args):
    return json.loads(sp.check_output(['ffprobe','-v','error',*args,'-of','json',src]))
tracks=probe('-show_streams','-show_format')
v,a=tracks['streams']
assert [v[key] for key in ('color_space','color_transfer','color_primaries')]==['bt709']*3 and v['color_range']=='tv'
print('H.264 / limited-range BT.709 / AAC stereo. Bytes', tracks['format']['size'])
assert (v['codec_name'],v['width'],v['height'],v['pix_fmt'])==('h264',1920,1080,'yuv420p')
assert (a['codec_name'],a['channels'],int(a['sample_rate']))==('aac',2,48000)
assert int(v['nb_frames'])==2040 and Fraction(v['avg_frame_rate'])==30
for stream in (tracks['format'],v,a):
    assert abs(float(stream['duration'])-68)<.001
    assert abs(float(stream['start_time']))<.001
frames=probe('-select_streams','v','-show_entries','packet=pts_time')['packets']
pts=sorted(float(p['pts_time']) for p in frames)
assert len(pts)==2040 and np.max(np.abs(np.array(pts)-np.arange(2040)/30))<.000001
def decode(*args):
    return sp.check_output(['ffmpeg','-v','error','-xerror','-i',src,*args,'-'])
audio=np.frombuffer(decode('-vn','-t','68','-f','f32le'),np.float32).reshape(-1,2)
assert (len(audio),audio.shape[1])==(48000*68,2) and np.isfinite(audio).all()
assert np.max(np.abs(audio))<1.0 and .01<np.std(audio)<.5
gray=np.frombuffer(decode('-an','-vf','scale=160:90,format=gray','-fps_mode','passthrough','-f','rawvideo'),np.uint8).reshape(-1,90,160)
assert len(gray)==2040
diff=np.mean(np.abs(np.diff(gray.astype(np.int16),axis=0)),axis=(1,2))
print(f"{len(gray)} video frames verified, 1920 x 1080 at 30 fps. 68.000 seconds.")
print(f"{len(audio)} stereo samples at 48 kHz. Decoded peak {20*np.log10(abs(audio).max()):.2f} dBFS.")
print('Still frame pairs at',np.flatnonzero(diff==0).tolist())
print('Frames with strongest change',np.argsort(diff)[::-1][:12],np.sort(diff)[::-1][:12].round(2))
print('1 second mean luma',gray.reshape(68,-1).mean(axis=1).round(1))
