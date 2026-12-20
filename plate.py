"""Plot three emission events from ./trace on the matching original RGB frame."""
from PIL import Image,ImageFont,ImageDraw
from pathlib import Path
import math,csv,subprocess,io
import numpy as np
W,H=1920,1080
raw=Path("picture.rgb")
if raw.exists() and raw.stat().st_size>=61*W*H*3:
    with raw.open("rb") as f:
        f.seek(60*W*H*3)
        still=Image.frombytes("RGB",(W,H),f.read(W*H*3))
else:
    still=Image.open("check0060.ppm").convert("RGB")
assert still.size==(W,H)
with open('trace.csv') as table:
    header=next(table)
    target=next(table).split(',')[0]
    paths=[p for p in csv.DictReader(table) if p['refine']=='8']
assert len(paths)==3
import re
vis=Path('visibility.txt').read_text()
assert f'Particle {target},' in vis
trans=[100*float(v) for v in re.findall(r'T_full=([0-9.e+-]+)',vis)]
assert len(trans)==3
S=2
top=254
total=1804
navy='#080d15'
white='#f3f5f8'
ink='#bfc9d8'
faint='#8695a9'
gold='#ffca83'
accents=['#ffce87','#80e4ff','#c6abff']
img=Image.new("RGB",(W*S,total*S),navy)
img.paste(still.resize((W*S,H*S),Image.Resampling.LANCZOS),(0,top*S))
d=ImageDraw.Draw(img)
def font(size,bold=False):
    return ImageFont.truetype('fonts/DMSans_'+('700Bold' if bold else '400Regular')+'.ttf',int(S*size))
def text(x,y,s,size=32,fill=white,bold=False,anchor='ls',space=0):
    f=font(size,bold)
    if not space:
        d.text((S*x,S*y),s,font=f,fill=fill,anchor=anchor)
        return
    for ch in s:
        d.text((S*x,S*y),ch,font=f,fill=fill,anchor=anchor)
        x+=space+f.getlength(ch)/S
def line(p,q,fill=ink,w=1):
    d.line([tuple(round(i*S) for i in v) for v in [p,q]],fill=fill,width=int(S*w))
def disk(x,y,r,fill=None,outline=None,w=1):
    d.ellipse(tuple(round(t*S) for t in (x-r,y-r,x+r,y+r)),fill=fill,outline=outline,width=int(S*w))
text(84,69,'LIGHTFALL IV',25,gold,True,space=4.7)
line((350,60),(450,60),gold,2)
text(479,69,'LIGHT TRAVEL TIME',25,ink,True,space=3.4)
text(1835,69,'FRAME 0060    /    2.017 s',25,ink,True,'rs')
text(80,171,'One particle, three paths',83,white,True)
text(84,225,f'Three rays reach the camera together from particle {int(target):,} in a prograde orbit at r = 9.076 GM/c².',32,ink)
# Mark computed centers, including subpixel positions, without altering the film.
for m,p in enumerate(paths):
    x,y=float(p['x']),float(p['y'])+top
    qx,qy=[(477,top+126),(1487,top+948),(505,top+838)][m]
    v=np.array([qx-x,qy-y])
    v/=np.linalg.norm(v)
    col=accents[m]
    for w,c in [(8,navy),(3,col)]:
        line((x+22*v[0],y+22*v[1]),(qx,qy),c,w)
    disk(x,y,23,None,navy,8)
    disk(x,y,21,None,col,3)
    disk(x,y,6,navy)
    disk(x,y,3.8,col)
    disk(qx,qy,36,navy,col,3)
    text(qx,qy-1,p['path'],36,col,True,'mm')
for i,p in enumerate(paths):
    x=84+602*i
    col=accents[i]
    line((x,top+H+44),(x+544,top+H+44),col,2)
    text(x,top+H+102,('A    UPPER ARC','B    LOWER ARC','C    HIGHER ORDER')[i],25,col,True,space=2.7)
    delay=float(p['earlier_s'])
    text(x,top+H+178,'Reference' if i==0 else f'{delay:.1f} s earlier',51,white,True)
    delayM=float(p['delay_M'])
    text(x,top+H+233,f'Travel time   {delayM*4.9254909476:.2f} s',32,ink)
    text(x,top+H+281,f"Pixel  ({float(p['x']):.2f},  {float(p['y']):.2f})",30,ink)
    text(x,top+H+329,f'Est. transmission   {trans[i]:.2f}%',30,ink)
line((84,total-90),(1835,total-90),'#394453',1)
text(84,total-38,'Times use the Boyer–Lindquist clock. The rings mark calculated centers. Foreground gas dims each image.',29,ink)
img.resize((W,total),Image.Resampling.LANCZOS).save('Lightfall_IV_Trace.png',compress_level=7)
