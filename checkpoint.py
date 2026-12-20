"""Resume in 60-frame chunks after interruption. Never decode a movie to get inputs."""
from pathlib import Path
import os,subprocess as sp,time,hashlib,json
os.environ['OMP_WAIT_POLICY']='PASSIVE'
raw=Path('picture.rgb')
block=60
byte_count=1920*1080*3
def digest(file):
    with open(file,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
identity={fn:digest(fn) for fn in ('render','volume.bin','stars.raw')}
record=Path('resume.json')
def save(d):
    tmp=record.with_suffix('.tmp')
    tmp.write_text(json.dumps(d,indent=2))
    tmp.replace(record)
if record.exists():
    state=json.loads(record.read_text())
    if state['build']!=identity:raise SystemExit('New program or data. Move picture.rgb and resume.json together before a fresh run.')
else:
    if raw.exists():raise SystemExit('Existing RGB stream has no checkpoint. Preserve it in another directory first.')
    state={'build':identity,'next':0,'chunks':[]}
    save(state)
pos=state['next']
if pos and (not raw.exists() or raw.stat().st_size<pos*byte_count):
    raise SystemExit('Missing complete frames before checkpoint.')
with raw.open('ab') as out,open('picture.log','a') as log:
    out.truncate(pos*byte_count)
    out.seek(0,2)
    for start in range(pos,2040,block):
        stop=min(2040,start+block)
        wall=time.monotonic()
        sp.run(['./render',str(start),str(stop-1),'1080','pipe'],stdout=out,stderr=log,check=True)
        os.fsync(out.fileno())
        assert raw.stat().st_size==stop*byte_count
        duration=time.monotonic()-wall
        state['next']=stop
        state['chunks'].append(dict(first=start,last=stop-1,elapsed_s=round(duration,3)))
        save(state)
        print(f'{stop}/2040 committed, {duration:.1f} s for last block',flush=True)
print('Complete RGB stream',raw.stat().st_size,flush=True)
