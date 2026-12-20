# Python 3, standard library. One pixel direction from frame 60.
# Hamiltonian in Boyer-Lindquist coordinates, past-directed Mino steps.
from math import sin,cos,sqrt,pi,remainder
a=.95
R=41.4719696044922
th=pi/2-.147705093026161
b=-.051182746887207
x,y=860.07832184596,621.81132111766    # path C
X=(x-960)*.00185185181908309-.0278179664164782
Y=(540-y)*.00185185181908309+.0843495428562164
f=3.30718803405762
v=sqrt(X*X+Y*Y+f*f)
S=R*R+(a*cos(th))**2
D=R*R-2*R+a*a
A=(R*R+a*a)**2-D*(a*sin(th))**2
L=-sqrt(A/S)*sin(th)*(X*cos(b)+Y*sin(b))/v
E=sqrt(S*D/A)+2*a*R*L/A
p=[R,th,-.263386011123657,0,sqrt(S/D)*f/v,
   sqrt(S)*(Y*cos(b)-X*sin(b))/v]

def rhs(r,t,phi,delay,pr,pt):
    s=sin(t)
    B=r*r+a*a
    d=B-2*r
    w=(B*E-a*L)/d
    return [-d*pr,-pt,a*E-a*w-L/s**2,B*w+a*(L-a*E*s*s),
            (r-1)*(pr*pr+w*w)-2*r*E*w,cos(t)*((a*E)**2*s-L*L/s**3)]

N=32768
h=2.484181200330783/N
def step(k,q):
    return [x+q*h*y for x,y in zip(p,k)]
for i in range(N):
    k=rhs(*p)
    m=rhs(*step(k,.5))
    n=rhs(*step(m,.5))
    o=rhs(*step(n,1))
    p=step([i+2*j+2*k+l for i,j,k,l in zip(k,m,n,o)],1/6)

r,t,phi,delay=p[:4]
event=3.17712736129761+.0353443920612335*(51.4451933251134-delay)
err=(r-9.07606887817383,cos(t)-.015917282551527,remainder(phi-event,2*pi))
print("Back-traced r, cos(theta), delay", r,cos(t),delay*4.9254909476,"s")
print("Residuals",err)
assert max(map(abs,err))<1e-6

