"""Typeset the ten pop-ups as individual supersampled transparent layers."""
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
import io
from matplotlib import rc_context, mathtext
from matplotlib.font_manager import FontProperties

# Supersample the text layers at four times the final pixel dimensions. Only the
# typography uses this scale.
S=4
LIGHT=(255,248,237,255)
GOLD=(255,194,124,255)
BODY=(236,236,237,255)
# Start, end, frame anchor, context, title, caption, equation
chapters=[
 (1.0,6.52,98,87,'Kerr spacetime','A million Suns',
   ['Angular momentum J sets the spin.','It is 95% of the Kerr spin limit.'],
   r'a_*=\frac{cJ}{GM^2}=0.95'),
 (7.12,12.95,1194,88,'Null geodesics','The same gas twice',
   ['Light can loop around the hole.','Longer paths show older images.'],
   r'g_{\mu\nu}k^\mu k^\nu=0,\quad \frac{Dk^\mu}{d\lambda}=0'),
 (13.55,19.37,1194,92,'Event horizon','A one-way surface',
   ['Light cannot escape from within.','We use units with G = c = M = 1.'],
   r'r_+=1+\sqrt{1-a_*^2}\simeq1.312'),
 (20.02,25.72,1194,340,'Prograde motion','Orbital shear',
   ['Inner clouds overtake outer ones,','stretching bright knots into arcs.'],
   r'\Omega=\frac{d\phi}{dt}=\frac{1}{r^{3/2}+a_*}'),
 (26.35,32.42,97,354,'Stable orbits   /   ISCO','One lap in 113 s',
   ['A distant clock times the innermost','stable circular orbit at r = 1.937.'],
   r'r^2-6r+8a_*\sqrt{r}-3a_*^2=0'),
 (33.0,38.77,98,619,'Frame dragging','Carried by spin',
   ['Even with zero angular momentum,','an observer turns with the hole.'],
   r'\omega=-\frac{g_{t\phi}}{g_{\phi\phi}}'),
 (39.40,45.30,98,605,'Doppler and redshift','Beamed light',
   ['Motion and gravity shift frequency.','Approaching gas beams light at us.'],
   r'I_{\rm obs}=g^4I_{\rm em},\quad g=\frac{\nu_{\rm obs}}{\nu_{\rm em}}'),
 (46.02,51.90,99,92,'5,242,880 particles','Inside the disk',
   ['Each cloud emits and absorbs light.','Optical depth sets transmission T.'],
   r'T=\exp\!\left(-\sum_i\tau_i\right)'),
 (52.54,58.17,1190,609,'The ergosphere','No standing still',
   ['Within the static limit, no object','can stay fixed relative to the stars.'],
   r'r_{\rm stat}=1+\sqrt{1-a_*^2\cos^2\theta}'),
 (58.88,64.22,98,96,'Free fall   /   E = 1, L = Q = 0','Through the horizon',
   ['From r = 8 the fall takes 47.7 s','on the camera’s clock.'],
   r'\frac{dr}{d\tau}=-\frac{\sqrt{2r(r^2+a_*^2)}}{r^2+a_*^2\cos^2\theta}')
]
def font(size,bold=False):
    return ImageFont.truetype('fonts/DMSans_'+('700Bold' if bold else '400Regular')+'.ttf',int(S*size))

# MathText turns the authored equation strings into transparent raster artwork.
# The C++ solver computes the actual photon trajectories separately.
def equation(tex,size=54):
    fp=FontProperties(size=size, math_fontfamily='stix')
    out=io.BytesIO()
    with rc_context({'savefig.transparent':True,'mathtext.fontset':'stix','mathtext.default':'it'}):
        mathtext.math_to_image('$'+tex+'$',out,prop=fp,format='png',dpi=72*S,color='#ffe0b9')
    a=Image.open(out).convert('RGBA')
    return a.crop(a.getbbox())

# Draw the heading, interpretation and equation on separate canvases so the
# compositor can animate them independently.
def layer(title,heading,body,tex,k):
    l=[]
    for i in range(3):
        im=Image.new('RGBA',(660*S,382*S))
        d=ImageDraw.Draw(im)
        def word(x,y,s,f,color,space=0):
            p=x*S
            for c in s:
                d.text((p,y*S),c,font=f,fill=color,anchor='ls')
                p+=f.getlength(c)+space*S
            return round(p/S,1)
        if i==0:
            word(1,29,f'{k+1:02}',font(21,True),GOLD,1.35)
            d.line((45*S,21*S,112*S,21*S),fill=GOLD,width=S*2)
            w=word(130,29,title.upper(),font(21,True),GOLD,3.55)
        if i==1:
            a=word(0,104,heading,font(63,False),LIGHT,-1.7)
            b=max(word(1,165+44*j,s,font(34),BODY,-.4) for j,s in enumerate(body))
        if i==2:
            q=equation(tex,54 if k!=9 else 49)
            im.alpha_composite(q,(3*S,293*S-q.height//2))

        # Filter the oversized artwork down to its output dimensions for smooth
        # edges.
        l.append(im.resize((660,382),Image.Resampling.LANCZOS))
    print(k,w,a,b,q.width/S,q.height/S)
    assert max(w,a,b,q.width/S)<645 and q.height/S<149
    return l

# A soft, local darkening mask maintains contrast over bright gas. The gradient
# follows the anchor on the left or right side of the screen.
def vignette(x,y,k):
    w,h=1920,1080
    Y,X=np.mgrid[0:h,0:w].astype(np.float32)
    dx=np.maximum(0,(X-x-486) if x<600 else (x+80-X))/443
    dy=np.maximum(0,abs(Y-y-170)-99)/310
    A=(.72,.76,.80,.85,.82,.86,.89,.86,.84,.86)[k]*np.exp(-1.9*(dx**2+dy**2))
    im=np.zeros((h,w,4),np.uint8)
    im[:,:,:3]=(2,4,10)
    im[:,:,3]=np.rint(A*255)
    return Image.fromarray(im)

# Write the cue timings and raw four-channel layers read by letters.cpp. The PNG
# files provide inspectable copies.
def author():
    Path('ink').mkdir(exist_ok=True)
    with open('ink/cues.txt','w') as f:
        for i,(start,end,x,y,*c) in enumerate(chapters):
            print(start,end,x,y,file=f)
            for j,im in enumerate([vignette(x,y,i)]+layer(*c,i)):
                im.save(f'ink/{i}-{j}.png')
                Path(f'ink/{i}-{j}.rgba').write_bytes(im.tobytes())

# Optional caption layout preview for a still. The final film uses the C++
# compositor to apply animated fades and offsets.
def still(frame,k):
    a=Image.open(f'check{frame:04d}.ppm').convert('RGBA').resize((1920,1080))
    a.alpha_composite(Image.open(f'ink/{k}-0.png'))
    for i in range(1,4):a.alpha_composite(Image.open(f'ink/{k}-{i}.png'),chapters[k][2:4])
    a.convert('RGB').save(f'panel{k}.jpg',quality=96,subsampling=0)
if __name__=='__main__':author()
