"""Small sample-free offline stereo synthesizer. Durations are in seconds."""
import numpy as np
from scipy import signal, ndimage
from scipy.io import wavfile

fs=48000
seconds=68
N=fs*seconds
rng=np.random.default_rng(52942880)
tau=np.float32(2*np.pi)
sin=np.sin
cos=np.cos
exp=np.exp
dub=np.zeros((N,2),np.float32)
room=np.zeros_like(dub)
echo=np.zeros_like(dub)
def ticks(d):
    return np.arange(round(fs*d),dtype=np.float32)/fs
def hz(m):
    return 440*2**((m-69)/12)
def ss(a,b,t):
    v=np.clip((t-a)/(b-a),0,1)
    return v*v*(3-2*v)
def noise(t):
    return rng.standard_normal(t.size,dtype=np.float32)
def filt(x,band,order=2,kind='bandpass'):
    return signal.sosfilt(signal.butter(order,band,btype=kind,fs=fs,output='sos'),x,axis=0).astype(np.float32)
def color(t,lo,hi):
    s=filt(noise(t),(lo,hi))
    return s/(s.std()+1.e-7)
def pan(start,x,vol,pos=0,send=.25,delay=0):
    i=round(start*fs)
    j=max(-i,0)
    k=min(len(x),N-i)
    if k<=j: return
    sl=slice(i+j,i+k)
    z=x[j:k].astype(np.float32)*vol
    p=pos if np.isscalar(pos) else pos[j:k]
    for ch,u in [(0,-1),(1,1)]:
        a=z*np.sqrt(np.maximum(0,(1+p*u)*.5))
        dub[sl,ch]+=a
        room[sl,ch]+=a*send
        if delay:echo[sl,ch]+=a*delay
def drift(t,rate):
    return np.sin(t*rate*tau+rng.random()*tau)
def phase(f):
    return np.cumsum(f,dtype=np.float64)*(2*np.pi/fs)
def table(f,kind,bright):
    # Harmonic envelopes include body resonances or broad vowel formants.
    n=4096
    c=np.zeros(n//2+1,np.complex64)
    h=np.arange(1,min(90,int(12000/f))+1)
    a=h*f
    def peak(center,bw):
        return np.exp(-((a-center)/bw)**2)
    if kind=='strings':
        s=(.69+.38*peak(459,199)+.55*peak(1110,404)+.84*peak(2450,670))/h**.90
        s*=np.exp(-a/(1910+bright*5900))
        s*=rng.uniform(.76,1.05,len(h))
        ph=rng.uniform(-.45,.45,len(h))
    if kind=='choir':
        s=(.12+.84*peak(430+226*bright,118+95*bright)+.59*peak(926+127*bright,148)+.17*peak(2320,235))/h**.88
        s*=np.exp(-a/4400.)
        ph=rng.uniform(-.8,.8,len(h))
    if kind=='horn':
        s=(.83+.94*peak(556,302)+.4*peak(986,240))/h**.73
        s*=np.exp(-a/(420+bright*1320))
        ph=.12*np.sin(h*.46)
    if kind=='organ':
        s=np.zeros(len(h))
        for k,r in [(1,1),(2,.51),(3,.31),(4,.13),(5,.082),(6,.077),(8,.066),(12,.048),(16,.018)]:
            if k<=len(h):s[k-1]=r*(1 if k<4 else .61+bright)
        ph=.1*h
    c[h]=s*np.exp(1j*ph)
    x=np.fft.irfft(c).astype(np.float32)
    return np.r_[x,x[0]]*(.62/x.std())
def scan(w,p):
    n=len(w)-1
    x=p*n
    ix=x.astype(np.int32)
    frac=(x-ix).astype(np.float32)
    i=ix&(n-1)
    return w[i]+(w[i+1]-w[i])*frac
def group(start,m,dur,vol,kind='strings',attack=.44,release=.55,pos=0,players=4,send=.43):
    f=hz(m)
    t=ticks(dur+release)
    for i in range(players):
        a=attack*rng.uniform(.8,1.17)
        swell=ss(0,a,t)*ss(dur+release,dur-.12,t)
        bow=.72+.26*ss(0,dur,t)+.065*drift(t,.49)+.042*drift(t,.24)
        if kind=='horn':
            swell*=.79+.29*ss(dur,attack,t)
        if kind=='organ':bow=.96+.02*drift(t,.39)
        cents=(i-(players-1)*.5)*(8.3/players)+rng.normal()*.89
        cents=cents+1.6*drift(t,.30)+.92*drift(t,.81)
        if kind=='strings' or kind=='choir':
            cents+=rng.uniform(4.5,9.1)*drift(t,rng.uniform(4.56,5.67))*ss(.1,.45,t)
        if kind=='horn':cents-=29*exp(-t*14)
        if kind=='organ':cents*=.31
        p=phase(f*(1+cents*.00057762))/(2*np.pi)+rng.uniform(.4,1.4)
        l=scan(table(f,kind,0),p)
        h=scan(table(f,kind,1),p)
        x=(l+(h-l)*(.72*swell**2+.13))*swell*bow
        ch=np.clip(pos+.62*(2*(i+.5)/players-1)+rng.uniform(-.07,.07),-.94,.94)
        pan(start+rng.uniform(-.028,.028),x,vol/np.sqrt(players),ch,send)
def key(start,m,vol,pos=0,decay=1.6):
    # Felt hammer and stiff string partials with slightly split unisons.
    f=hz(m);t=ticks(3.9*decay+.05)
    x=np.zeros_like(t)
    for h,amp in [(1,1),(2,.40),(3,.24),(4,.135),(5,.077),(6,.055),(7,.028),(8,.028),(9,.014),(11,.016)]:
        freq=h*f*np.sqrt(1+.00018*h*h)
        if freq>15000:continue
        env=exp(-t*((.89+.4*h)/decay))
        p=tau*t*freq
        x+=amp*env*(.68*sin(p+.7*h)+.32*sin(p*1.00164+1.03*h))
    x+=.047*color(t,410,3950)*exp(-t*72)
    x+=.061*sin(t*2.013*tau*f)*exp(-t*1.53)
    x*=ss(0,.006,t)*ss(t[-1],t[-1]-.12,t)
    pan(start,x,vol,pos,.75,.34)
def pluck(start,m,vol,pos,muted=False):
    f=hz(m)
    t=ticks(.89 if muted else 1.65)
    a=1.3 if muted else .78
    p=tau*f*(t-.0007*exp(-t*62))
    x=sin(p)*exp(-t*6.4*a)+.46*sin(2*p)*exp(-t*8.6*a)+.23*sin(3*p)*exp(-t*13*a)+.132*sin(4*p)*exp(-t*16*a)
    x+=.025*color(t,1600,5400)*exp(-t*34)
    x*=ss(0,.016 if muted else .008,t)
    pan(start,x,vol,pos,.35,.13 if muted else .39)
def low(start,m,dur,vol,attack=.12,release=.54):
    t=ticks(dur+release);f=hz(m)
    p=t*tau*f+.025*sin(6.7*t)
    x=(sin(p)+.32*sin(2*p-.4)+.065*sin(3*p))*ss(0,attack,t)*ss(dur+release,dur-.1,t)
    pan(start,x,vol,0,.065)
def drum(start,m,vol,scale=1,wide=.09):
    t=ticks(3.2*scale);a=t/scale; f=hz(m)
    p=tau*(f*t+1.78*scale*(1-exp(-a*27))+1.2*scale*(1-exp(-a*5)))
    x=(sin(p)+.41*sin(p*1.508)*exp(-a*3)+.26*sin(p*2.015+.39)*exp(-a*2.2))*exp(-a*3.1)
    x+=.20*color(t,60,194)*exp(-a*7)
    x+=.055*color(t,250,1460)*exp(-a*23)
    x+=.022*color(t,2000,5300)*exp(-a*94)
    pan(start,np.tanh(x*1.35)*ss(0,.008,t),vol,rng.uniform(-wide,wide),.46)
def impact(start,m,vol):
    t=ticks(5.2)
    f=hz(m)
    p=tau*((f-.8)*t+4.1*(1-exp(-t*4.4))+.83*(1-exp(-t*68)))
    x=np.tanh(1.09*sin(p)+.44*sin(2*p)+.19*sin(3*p))*exp(-t*1.42)
    pan(start,x*ss(0,.008,t),vol,0,.16)
    for side in (-1,1):
        a=.49*color(t,32,89)+.16*color(t,96,226)+.044*color(t,400,1430)*exp(-t*4)
        pan(start,a*exp(-t*1.55)*ss(0,.039,t),vol*.59,.54*side,.51)
    drum(start,m+12,vol*.43,1.7)
def rush(start,peak,end,vol,cold=True):
    t=ticks(end-start);p=peak-start
    for side in (-1,1):
        panpos=side*(.35+.46*ss(0,p,t))
        env=ss(0,p,t)**2*ss(end-start,p,t)**1.39
        wind=color(t,47,194)*.70+color(t,225,617)*.24+color(t,540,2360)*.10
        wind+=.068*color(t,2600,12500)*ss(0,p,t)
        if cold:
            wind+=.17*color(t,1000,3300)*exp(-np.abs(t-p)*4)
        pan(start,wind*env,vol,panpos,.42)
def streak(start,dur,vol,pos):
    t=ticks(dur); a=t/dur
    x=color(t,410,1290)*.29+color(t,74,510)*.81+color(t,2150,7990)*.14
    x+=.19*sin(phase(178+405*ss(.83,.23,a)))
    pan(start,x*exp(-((a-.5)*5.7)**2)*ss(0,.1,a)*ss(1,.9,a),vol,pos*(ss(.1,.95,a)*1.8-.9),.43)
def rise(start,end,m,vol):
    t=ticks(end-start); a=t/t[-1]
    for i in range(-2,3):
        q=a*2.15+i
        f=hz(m)*np.exp2(q)
        e=exp(-((q-.10)/1.07)**2)*ss(0,.92,a)*ss(1,.97,a)
        p=phase(f)
        pan(start,(sin(p)+.17*sin(2.003*p))*e,vol,.57*sin(5*a+i),.47)
def space():
    # A dotted eighth note tape delay, then a synthetic concert hall.
    for i in range(1,6):
        off=round((.625*i+.006*(i%2))*fs)
        z=filt(echo,(238,4470/i**.27))[:-off,::(-1 if i%2 else 1)]
        dub[off:]+=z*(.59**i)
        room[off:]+=z*(.56**i)
    t=ticks(8.7)
    for side in (0,1):
        ir=np.zeros_like(t)
        for lo,hi,decay,w in [(67,310,1.58,.50),(300,1610,1.49,.72),(1400,5300,1.13,.37),(4500,12800,.79,.18)]:
            ir+=w*color(t,lo,hi)*exp(-t/decay)
        ir*=ss(.02,.13,t)*ss(8.7,7.0,t)
        ir*=.73/np.sqrt(np.sum(ir*ir))
        for s in (.039,.061,.083,.101,.142,.171,.217,.289):
            ir[int((s+rng.uniform(-.008,.008))*fs)]+=rng.uniform(-.15,.16)
        z=.86*room[:,side]+.44*room[:,1-side]
        dub[:,side]+=signal.fftconvolve(filt(z,(102,12500)),ir)[:N]*.80

def master():
    space()
    t=ticks(seconds)
    mix=filt(dub,23,2,'highpass')
    # Mono compatible sub-bass, linked stereo gain control, soft peak saturation.
    mid=mix.mean(axis=1)
    side=filt((mix[:,0]-mix[:,1])*.5,116,2,'highpass')
    mix=np.column_stack((mid+side,mid-side))
    x=np.mean(mix**2,axis=1)
    rms=np.sqrt(np.clip(ndimage.uniform_filter1d(x,int(fs*.29)),.0000001,None))
    print("Pre-master RMS by second",np.round(np.sqrt(x.reshape(seconds,fs).mean(axis=1)),4),flush=True)
    gain=(1+np.power(rms/.175,3))**(-.15)
    gain=ndimage.uniform_filter1d(gain,int(fs*.16))
    # Tilt up the quiet upper harmonics and leave the opening intimate.
    mix+=.43*filt(mix,2060,1,'highpass')
    mix+=.35*filt(mix,4105,1,'highpass')
    contour=.83+.11*ss(2,9,t)+.06*ss(17,24,t)
    mix=np.tanh(mix*(contour*gain)[:,None]*1.92)*.88
    mix*=((ss(0,.35,t)*ss(67.991,67.63,t))[:,None])
    wavfile.write('score.wav',fs,mix.astype(np.float32))
    print('Peak',abs(mix).max(),'RMS',np.mean(mix**2)**.5,flush=True)

def glint(at,dur,vol):
    # A thin, struck metal wash. Inharmonic modes excited by a noise impulse.
    t=ticks(dur)
    for side in (-1,1):
        a=color(t,4430,14100)*.70+color(t,2600,7300)*.35
        for i in range(13):
            f=rng.uniform(2680,11500)
            a+=.093*sin(t*tau*f+rng.uniform(0,tau))*exp(-t*rng.uniform(2,7))
        env=ss(0,.044,t)*exp(-t*(4.4/dur))*ss(dur,dur*.84,t)
        pan(at+rng.random()*.01,a*env,vol,.78*side,.61)
