"""Mallet, bowed resonators and registration helpers from Lightfall II."""
from sound import *

def glass(at,m,vol,pos=0,reverse=False,length=5.8):
    # A mallet excites several slightly inharmonic modes of a glass resonator.
    t=ticks(length);f=hz(m)
    y=0
    for i,(r,a,decay) in enumerate([(1,1,1.92),(2.006,.28,1.22),(2.704,.143,.88),
            (3.984,.078,.71),(5.456,.09,.63),(6.322,.037,.20),(8.085,.03,.16)]):
        p=phase(f*r*(1+.00053*drift(t,.26)+.0018*exp(-t*11)))
        y+=a*(sin(p)+.42*sin(p*1.00145+.29))*exp(-t/decay)
    y+=.043*color(t,2100,8370)*exp(-t*38)
    y*=ss(0,.018,t)*ss(length,length-.66,t)
    if reverse:pan(at-length,y[::-1],vol,pos,.91,.08)
    else:pan(at,y,vol,pos,.92,.35)

def harmonics(at,m,d,vol,side,fall=False):
    # A bowed glass choir with slow pitch convergence and stereo beats.
    t=ticks(d);f=hz(m);env=ss(0,.53*d,t)*ss(d,.68*d,t)
    for k in (-1,1):
        cents=k*(.0033+.0026*drift(t,.17)+(.028 if fall else -.041)*ss(.74*d,0,t))
        p=phase(f*(1+cents))
        z=sin(p)+.22*sin(p*2.00046)+.091*sin(p*3.018+.12*drift(t,.54))+.05*sin(p*4.77)
        pan(at,z*env*(.73+.26*drift(t,.19)),vol,side*.33+k*.55,.84)
def arc(at,m,d,vol,side,up=True):
    # Two diapasons bending a semitone in contrary motion.
    t=ticks(d)
    f=hz(m)*np.exp2(((1 if up else -1)*ss(.24*d,.86*d,t))/12)
    p=phase(f*(1+drift(t,.41)*.0011))
    v=(sin(p)+.31*sin(1.999*p)+.043*sin(3.008*p))*ss(0,d*.64,t)*ss(d,.73*d,t)
    pan(at,v,vol,side*cos(t*3.14159/d),.81)
def gong(at,m,v):
    t=ticks(7.5); f=hz(m)
    for side in (-1,1):
        y=0
        for k,r in enumerate([1.,1.005,1.49,2.01,2.71,3.966,5.51,7.04,9.12,11.24,17.1]):
            p=phase(f*r*(1+rng.uniform(-.002,.002)+.029*exp(-t*.92)+.017*exp(-t*7)))
            y+=sin(p+.48*drift(t,.4+k*.02))*exp(-t*(.33+.073*k))*1.22**(-k)
        pan(at,y*ss(0,.095,t)*ss(t[-1],5,t),v,side*.63,.82)
def chord(at,d,tones,amp,kind='organ',attack=.68,release=1.19,players=3):
    seats=(-.15,.22,-.33,.38,-.29,.21,-.19,.25)
    for i,m in enumerate(tones):
        group(at+i*.017,m,d-i*.015,amp*(.92 if m<49 else .75 if m<60 else .59 if m<68 else .39),
              kind,attack,release,seats[i],players,.67 if kind=='choir' else .52)
