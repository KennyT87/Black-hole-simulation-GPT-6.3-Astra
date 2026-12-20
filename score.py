"""The Weight of a Second. Original 68-second stereo cue for Lightfall IV.
All sounds are generated here, in sound.py and bells.py, with a fixed RNG.
Beat 72 is the handoff to the free-fall camera. Frame 2026 cuts the direct sound.
"""
from sound import *
from bells import glass, harmonics, arc, gong, chord

beat=60/72
bar=beat*4
horizon=67.55

def bowed(at,m,d,amp,p):
    # A slow portamento into two bowed strings. Hair noise follows bow pressure.
    t=ticks(d)
    f=hz(m)
    for k in (-1,1):
        vib=(.0007+.0031*ss(.24,d*.68,t))*sin(tau*5.08*t+drift(t,.47))
        ph=phase(f*(1+k*.00155+.0009*drift(t,.38)+vib-.054*exp(-t*5)))
        x=sin(ph)+.39*sin(ph*2.0001)+.27*sin(ph*3.0004)+.061*sin(ph*5.002)
        x+=.19*sin(ph*4.002)*ss(0,d*.66,t)
        x+=.022*color(t,920,4180)
        pan(at,x*ss(0,.35,t)*ss(d,d*.72,t),amp,p+k*.29,.68)

def tide(at,m,d,amp):
    # Stagger the harmonics of a low passing chord across the stereo field.
    t=ticks(d)
    a=t/d
    for i,ratio in enumerate((.5,1,1.005,1.5,2,2.994,4.004,6,8.05)):
        f=hz(m)*ratio*(1+.048*(.5-ss(.26,.65,a))+.003*drift(t,.72))
        z=sin(phase(f))*(.21+ss(.04,.44+.034*i,a))
        z*=ss(0,.44,a)*ss(1,.51,a)
        pan(at,z,amp/(1+.18*i),(-1)**i*(.25+.49*sin(3.14*a)),.66,.08)

def relay(at,side,amp):
    # Soft clock made of a resonant membrane, a short switch and a second pulse.
    drum(at,40,amp,.78)
    drum(at+.28*beat,47,amp*.27,.42)
    t=ticks(.54)
    a=color(t,1230,4500)*exp(-t*94)*.62
    for f,v in [(620,.48),(1248,.25),(2601,.28),(4147,.10)]:
        a+=v*sin(t*tau*f+.41)*exp(-t*20)
    pan(at,a*ss(0,.003,t)*ss(.53,.36,t),amp*.42,side,.65,.25)

def fall(at,d,amp):
    # A Shepard-like descent follows the last shot. Each band fades as
    # another enters above it, so there is no pitch reset.
    t=ticks(d)
    u=t/d
    for j in range(-2,6):
        octave=j-.61*u-2.73*u**3
        f=hz(52)*np.exp2(octave)
        amp_env=exp(-((octave+.2)/1.31)**2)*ss(0,.46,u)*ss(1,.98,u)
        p=phase(f)
        pan(at,(sin(p)+.21*sin(p*2.01))*amp_env,amp,.46*sin(2.5*u+j),.44)
    for side in (-1,1):
        a=.33*color(t,47,105)+.16*color(t,380,1120)+.075*color(t,4800,9400)
        pan(at,a*ss(0,.97,u)**2,amp,side*.73,.15)

# Ambient pressure and a tiny high register behind the main motif.
print("Suspended glass and pressure waves",flush=True)
for k in (-1,1):
    t=ticks(seconds)
    bed=.59*color(t,43,99)+.23*color(t,138,308)+.093*color(t,570,1530)+.034*color(t,2500,8800)
    bed*=.81+.12*drift(t,.17)+.09*drift(t,.073)
    pan(0,bed,.019,k*.83,.41)
# A weak harmonic halo changes pitch before the main chord turns over.
for i,(at,n,d) in enumerate([(-2,71,12),(1,78,11),(6,79,8),(9,76,11),(15,74,8),
  (17,71,10),(22,83,10),(25,78,10),(29,86,9),(33,81,10),(38,76,8),
  (44,79,9),(47,71,9),(52,78,9),(56,83,8),(60,88,7.53),(62,76,5.6)]):
    harmonics(at,n,d,.013+.00052*i,.57*cos(at),i%2==0)
for k,(at,m,d) in enumerate([(0,78,8),(7.7,66,8.5),(15.1,70,8),(23.4,79,8),
                    (31,78,9.2),(40.1,72,8),(47.3,70,9.5),(52.5,72,8),(61.1,71,6.35)]):
    arc(at,m,d,.013+.0012*k,.56,k%2==0)
for i,(at,n) in enumerate([(3.3,71),(12,72),(20,71),(30,83),(37.5,78),(48.1,79),
                         (52.5,78),(56.7,75),(60,76),(67.55,83)]):
    glass(at-.05,n,.032,cos(at)*.57,True,3.8)
    if i%2==1:tide(at-3.78,n-36,7.2,.018+.0015*i)
# Twenty measures in E minor. The C natural over the B dominant below the
# disk resolves only after the handoff to the free-falling observer. Fields
# give bass, 16'/8' pipe registrations (MIDI notes), upper chord and power.
events=[
 (28,[40,47,54],[52,59,66,67],.41),
 (28,[40,47,52],[47,55,59,66],.57),
 (24,[36,43,52],[48,55,59,64],.70),
 (31,[43,50,59],[50,57,62,66],.74),
 (26,[38,45,54],[50,57,64,66],.93),
 (33,[40,45,52],[48,55,59,64],.84),
 (24,[36,43,50],[52,55,59,62],.94),
 (35,[42,47,52],[47,54,59,64],.65),
 (28,[40,47],   [54,59,66,71],.32),
 (24,[36,43,52],[55,59,62,67],.98),
 (31,[43,50,57],[50,59,62,66],1.01),
 (26,[38,45,52],[50,57,62,64],1.07),
 (28,[40,47,54],[52,59,66,67],1.1),
 (23,[35,42,50],[50,54,59,62],.99),
 (24,[36,43,52],[48,55,59,64],1.18),
 (33,[40,45,52],[48,55,59,64],1.22),
 (35,[42,47,54],[52,54,59,64],1.28),
 (23,[35,42,51],[51,54,60,63],1.28),
 (28,[40,47,54],[52,59,64,66],.96),
 (28,[40,47,52],[52,59,64,71],1.09)]
for k,(bass,pipes,strings,power) in enumerate(events):
    a=bar*k
    print('Measure',k+1,'at',round(a,2),flush=True)
    low(a-.14,bass,bar-.14,.131*power,1.21 if k==0 else .44,.8)
    chord(a-.3,bar+.09,pipes,.065*power,'organ',1.22 if k<5 else .58,1.02)
    chord(a-.4,bar+.19,strings,.038*power,'strings',1.56 if k<7 else .96,1.28,5)
    if k not in (0,1,3,7,13):
        chord(a-.29,bar+.06,strings[1:4],.048*power,'choir',1.78,1.4,4)
    if k in (4,5,6,9,10,11,12,14,15,16,17,19):
        chord(a-.36,bar-.11,pipes,.025*power,'horn',1.42,.77,4)
    if k in (0,2,4,6,9,11,12,14,16,17,18):
        impact(a,bass,.172*power)
        gong(a-.12,pipes[0],.022*power)
        glint(a,4.4,.007*power)
    if k in (0,1,8,18,19): continue
    # The figure rotates through three accents over each eight subdivisions.
    # Layer the interlocking answer one octave up as the camera enters the gas.
    for i in range(8):
        if k<4 and i not in (0,3,6):continue
        n=strings[[0,2,1,3,2,1,2,1][i]]
        at=a+i*.5*beat+.004*rng.normal()
        v=(1,.44,.53,.90,.48,.54,.88,.43)[i]*power
        pluck(at,n,.119*v,.44*sin(i*1.77),True)
        if k>=4:key(at+.016,n+12,.032*v,.39*cos(i*2.19),1.1)
        if k>=13:pluck(at+.25*beat,strings[(i+2)%4]+12,.046*v,.63*cos(i),True)
    if k!=7:
        for i in ([0,2] if k<6 else [0,1,2,3]):
            relay(a+i*beat,(-1)**i*.46,.094*power*(1 if i%2==0 else .69))

# A falling fifth and its semitone answer move between glass, hammered
# wire and the bowed solo. Repeat the question a tenth higher after the pole.
motif=[(.55,71,1),(2.6,64,.85),(3.5,66,.52),(5,67,.77),(6.5,66,.51),
 (8,71,.91),(10,72,.72),(11,67,.5),(12,69,.79),(14.5,74,.68),(16,78,.92),
 (18,76,.73),(19,74,.54),(20,72,.84),(21.5,71,.62),(23,67,.58),
 (24,64,.8),(26,71,.75),(28,66,.79),(30,64,.73),(32.5,78,.68),
 (34.75,83,.51),(36,86,.95),(37.5,79,.71),(38.5,81,.66),(40,83,.91),
 (41.5,81,.64),(42,79,.55),(44,78,.85),(45.5,74,.63),(47,76,.71),
 (48,83,.85),(50,78,.77),(51.5,79,.63),(52,78,.94),(54,74,.83),(55,71,.74),
 (56,76,.95),(57,79,.64),(58.5,83,.72),(60,84,.95),(61.5,79,.58),(63,76,.55),
 (64,83,.88),(65.5,81,.66),(67,76,.75),(68,75,1.),(70,78,.72),(71,84,.76),
 (72,83,1),(74,76,.7),(75,78,.47),(77,71,.64),(79,64,.58)]
for i,(b,n,v) in enumerate(motif):
    key(b*beat,n,.089*v,.24*cos(b*1.18),2.32)
    if i%2==0:glass(b*beat+.032,n,.035*v,-.47*sin(b*1.39))
for b,n,d in [(4,52,4.8),(9,55,3.4),(12,59,3.4),(16,57,4.1),(20,60,3.6),
              (24,59,4.2),(28,54,4.6),(32,59,3.8),(36,64,3.5),(39,67,2.4),
              (41,66,3.2),(44,62,3.8),(48,59,4.2),(52,54,3.8),(56,55,4.4),
              (60,60,3.4),(63,59,4.7),(68,63,4.3),(72,64,6),(78,59,3.0)]:
    bowed(b*beat-.26,n,d*beat+.55,.018 if b<32 else .025,-.14)

# Very close transits pan in opposite directions on each disk passage.
for at,d,a,p in [(46.8,1.95,.024,-.74),(48.6,1.7,.039,.92),(49.25,1.91,.042,-.84),
                 (50.34,2.48,.036,.89),(52.0,1.94,.035,-.92),(53.21,2.86,.049,.76),
                 (55.08,1.92,.025,.79)]:
    streak(at,d,a,p)
rise(24,30,47,.012)
rise(34,40,52,.019)
rise(42.4,46.67,48,.025)
rise(52.6,60,47,.038)
fall(59.78,7.92,.058)
glass(60.05,88,.055,.12)
group(61.2,64,6.3,.063,'organ',2.2,.35,.08,4,.63)
group(61.5,71,6.0,.049,'choir',2.4,.36,-.23,4,.74)
rush(64.08,67.49,67.81,.073,False)
impact(66.71,28,.16)
# Leave the reversal over the pole quiet, pull back the mix just before
# the observer handoff, let the hall carry through the last black frames.
t=ticks(seconds)
duck=(1-.48*ss(25.3,26.67,t)*ss(29.95,29.03,t))*(1-.5*ss(58.43,59.83,t)*ss(60.15,59.93,t))
dub[:]*=(duck*ss(horizon+.047,horizon-.028,t))[:,None]
# The low pedal opens a small space for each plucked downbeat.  A rounded
# envelope avoids a discontinuity when the phase rolls over to zero.
strength=ss(10,22,t)*ss(26.75,24,t)+ss(30,53,t)*ss(60,59,t)
phasebeat=(t/beat+.06)%1
breath=ss(0,.15,phasebeat)*ss(.85,.18,phasebeat)
dub[:]*=(1-.115*strength*breath)[:,None]
master()
