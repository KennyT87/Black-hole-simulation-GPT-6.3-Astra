"""Independent check of serialized ID, orbital state, cross section and mesh mass.
Run with standard NumPy floating point to catch invalid values even in fast builds.
"""
from pathlib import Path
import numpy as np
from math import pi, sqrt
NR,NP,NA,NZ=640,8192,1536,64
assert Path('particles.bin').stat().st_size==5*(1<<20)*64
assert Path('volume.bin').stat().st_size==NR*NA*NZ*8
particles=np.memmap('particles.bin','f4','r',shape=(NR,NP,16))
cache=np.memmap('volume.bin','u1','r',shape=(NR,NA,NZ,8))
expected=np.zeros(8)
actual=expected.copy()
ids=moved=0
minheight=1.
maxheight=-1.
min_move=np.inf
freqerr=0.
for i in range(NR):
    block=particles[i]
    assert np.array_equal(block[:,0].view('u4'),i*NP+np.arange(NP))
    ids+=len(block)
    assert np.isfinite(block[:,1:]).all()
    r,p,z,w,dr,dp,dz,tau=block[:,1:9].astype('f8').T
    light=block[:,9:].astype('f8')
    assert np.all(block[:,4:]>0) and np.all(abs(z)<.08)
    assert np.all(np.diff(p)>=0)
    assert 1.9372378<r.min()<=r.max()<32.5
    assert np.all((0<=p)&(p<2*pi))
    if i: assert np.all(particles[i-1,:,1]<r)
    minheight=min(minheight,min(z))
    maxheight=max(maxheight,max(z))
    freqerr=max(freqerr,np.max(abs(w-1/(r**1.5+.95))))
    # Reconstruct the two catalog positions from the actual record.
    # Cartesian distance in the chart is just a displacement check.
    rho=r*np.sqrt(1-z*z)
    x,y=rho*np.cos(p),rho*np.sin(p)
    distance=np.hypot(rho*np.cos(p+w)-x,rho*np.sin(p+w)-y)
    moved+=np.count_nonzero(distance>0)
    min_move=min(min_move,min(distance))
    # Integral over mu and mean over phi of the gaussian in one cohort.
    # The radial tent integrates to a single log-radius step. No optical
    # transfer, redshift, temperature, exposure or camera enters this test.
    cross=tau*dp/sqrt(2*pi)
    expected[0]+=cross.sum()
    expected[1:]+=(cross[:,None]*light).sum(axis=0)
    # Decode quantized moments using double precision independent of SIMD.
    cells=cache[i].astype('f8')/255.
    actual+=(cells*cells).sum(axis=(0,1))*np.array([224]+[4608]*7)*(.0025/NA)
assert moved==ids==5242880
print(f'{ids} serialized records, all IDs in sequence, finite parameters, positive widths and opacities.')
print(f'{moved} moved after 1 GM/c³, min chart displacement={min_move:.9g}.')
print(f'cos(theta) range [{minheight:.8g},{maxheight:.8g}]. Largest |Omega - 1/(r^1.5+a)| = {freqerr:.6g} /M.')
print('Integrated log-radius-mean moments, unfiltered particle sums vs decoded cache.')
print('Opacity first, then kappa times emission coefficient at the 7 heating knots.')
for i,(x,y) in enumerate(zip(expected/NR,actual/NR)):
    print(f'{i}    {x:11.8f}    {y:11.8f}    relative difference {y/x-1:+.6g}')
assert np.max(abs(actual/expected-1))<.005
print('Counts apply to catalog and positive deposits before quantization. No per-cloud visibility claim.')

