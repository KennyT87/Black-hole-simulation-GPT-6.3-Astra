# Group crossings by scaled Mino length. For each catalog entry,
# seek a nearby inverse solution in three distinct path-length ranges.
# These broad bins serve only as starting guesses, not as image orders.
import numpy as np
from scipy.spatial import cKDTree
n=350
gas=np.memmap('particles.bin','f4','r',shape=(640,8192,16))[n]
raw=np.fromfile('hits.bin','f4').reshape(-1,6)
x,y,s,z,phi,d=raw.T
D=[]; idx=[]
for mask in [s<3.42,(s>=3.42)&(s<6.45), (s>=6.45)&(s<10.25)]:
 a=np.nonzero(mask)[0]
 tree=cKDTree(raw[a,3:5])
 dist,i=tree.query(gas[:,[3,2]])
 D.append(dist)
 idx.append(a[i])
D=np.array(D).T
v=D/np.array([.008,.032,.048])
quality=np.linalg.norm(v,axis=1)-.37*np.log(np.maximum(1.e-6,gas[:,8]*(gas[:,9]*.65+gas[:,10]*.35)))
for i in np.argsort(quality)[:3100]:
 a=raw[np.array(idx)[:,i]][:,:3].copy()
 a[:,:2]+=.5
 print(i+n*8192,*a.ravel())
