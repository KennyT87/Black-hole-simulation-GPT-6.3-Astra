"""Verify the FLAC sample count and quantization and compare the two AAC bitstreams."""
import hashlib
import json
import subprocess as sp
import numpy as np
from scipy.io import wavfile

name='Lightfall_IV_Score.flac'
track=json.loads(sp.check_output(['ffprobe','-v','error','-show_streams','-of','json',name]))['streams'][0]
assert (track['codec_name'],int(track['bits_per_raw_sample']),track['channels'],int(track['sample_rate']))==('flac',24,2,48000)
raw=sp.check_output(['ffmpeg','-v','error','-xerror','-i',name,'-f','f32le','-'])
x=np.frombuffer(raw,'<f4').reshape(-1,2)
assert x.shape==(68*48000,2)
fs,y=wavfile.read('score.wav')
err=np.max(abs(x-y))
assert fs==48000 and err<=2**-23 and np.max(abs(x))<1
print('FLAC 24 bit / 48,000 Hz / stereo,',len(x),'samples per channel. Maximum error vs float master',float(err))
print('Stereo channel correlation %.5f. Peak %.3f dBFS, RMS %.3f dBFS.' %
      (np.corrcoef(x.T)[0,1],20*np.log10(abs(x).max()),10*np.log10(np.mean(x*x))))
def sound(path):
    data=sp.check_output(['ffmpeg','-v','error','-i',path,'-map','0:a:0','-c:a','copy','-f','adts','-'])
    return hashlib.sha256(data).hexdigest()
aa=sound('Lightfall_IV.mp4')
assert aa==sound('Lightfall_IV_Physics.mp4')
print('Both AAC streams agree, SHA-256 of ADTS',aa)
