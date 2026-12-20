"""Independent orbit check of three images of a moving emitter at frame 60.
Uses the exterior Boyer-Lindquist Hamiltonian, no C++ integrator calls.
Pixel positions from C++ are initial guesses only. Re-solve the three
boundary constraints with a fresh integrator and independent variables.
"""
import math
from math import sin, cos, sqrt, pi, remainder
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
import csv
with open('trace.csv') as table:
    cols=next(csv.reader(table))
    info=dict(zip(cols,map(float,next(csv.reader(table)))))
    paths=list(csv.DictReader(table))
a=.95
r0,mu,phi0,omega,R,lat,phiC,tC,cx,cy,F,b,pix=[info[k] for k in cols[1:]]
T=1.3271244e26/299792458**3

def orbit(x,y,lam):
    X=(x-960)*pix-cx
    Y=(540-y)*pix-cy
    f=1/sqrt(X*X+Y*Y+F*F)
    east,north,radial=f*(X*cos(b)+Y*sin(b)),f*(Y*cos(b)-X*sin(b)),f*F
    th=pi/2-lat
    S=R*R+a*a*cos(th)**2
    D=R*R-2*R+a*a
    A=(R*R+a*a)**2-a*a*D*sin(th)**2
    L=-sqrt(A/S)*sin(th)*east
    E=sqrt(S*D/A)+2*a*R*L/A
    init=[R,th,phiC,0,sqrt(S/D)*radial,sqrt(S)*north]
    # The canonical momenta p_r,p_theta point toward detection, the Mino
    # parameter here increases into the past. Delay=t_detection-t(lambda).
    # 2 Sigma H=Delta pr²+pth²+(L/sin(theta)-a E sin(theta))²-P²/Delta.
    def rhs(l,v):
        r,t,phi,delay,pr,pt=v
        s=sin(t)
        B=r*r+a*a
        D=B-2*r
        P=B*E-a*L
        return [-D*pr,-pt,-(a*P/D+L/s**2-a*E),B*P/D+a*(L-a*E*s*s),
                (r-1)*(pr*pr+(P/D)**2)-2*r*E*P/D,cos(t)*(a*a*E*E*s-L*L/s**3)]
    result=solve_ivp(rhs,(0,lam),init,method='DOP853',rtol=2e-12,atol=2e-14)
    assert result.success
    return result.y[:,-1]

def errors(z):
    r,t,p,d,*_=orbit(*z)
    return (r-r0,cos(t)-mu,remainder(p-phi0-omega*(tC-d),2*pi))

if __name__=="__main__":
    print('Independent exterior Hamiltonian / DOP853  |  frame 60  |  id',int(info['id']))
    print(' x,y in pixels from top left. D in GM/c³ of Boyer-Lindquist time.')
    print(' Expected hit r,cos(theta),initial azimuth,omega:',r0,mu,phi0,omega)
    print(' Max residual over r, cos(theta), azimuth is in mixed units.')
    for j,p in enumerate(paths[3:]):
        z=[float(p[key]) for key in ('x','y','lambda')]
        sol=root(errors,z,tol=2.e-12)
        x,y,lam=sol.x
        radius,th,ph,d,*_=orbit(x,y,lam)
        err=max(map(abs,errors(sol.x)))
        assert err<1.e-8
        if not j: ref=d
        print(f"{p['path']} x={x:.11f} y={y:.11f} Mino={lam:.15f} D={d:.12f} earlier={(d-ref)*T:.9f} s  residual={err:.3g}  azimuth sweep={abs(ph-phiC)*180/pi:.3f} deg")
        for q in paths[j::3]:
            dist=math.hypot(float(q['x'])-x,float(q['y'])-y)
            diff=abs(float(q['delay_M'])-d)*T
            print(f"  vs C++ h/{q['refine']}  displacement={dist:.6g} px  |D error|={diff:.6g} s  |relative delay error|={abs(float(q['earlier_s'])-(d-ref)*T):.6g} s")
            assert dist<.001 and diff<.001
    print('Solved for a moving center, without opacity. This checks rays, not pixel RGB or visibility.')

