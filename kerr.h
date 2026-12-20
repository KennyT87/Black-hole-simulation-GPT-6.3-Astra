#pragma once
#include "common.h"
#include <cassert>
#include <limits>

// LIGHTFALL IV. Geometrized Kerr, G=c=M=1. The unit is half the
// Schwarzschild radius used in III. All doubles in the trajectory solver.
namespace gr {
constexpr double PI_D=3.14159265358979323846;
constexpr double C=299792458., GM=1.e6*1.3271244e20;
constexpr double KM=GM/(C*C*1000), UNIT=GM/(C*C*C);
constexpr double A=.95;
inline double horizon(double a){return 1+sqrt(1-a*a);}
inline double ergo(double a,double mu){return 1+sqrt(1-a*a*mu*mu);}
inline double photon(double a){return 2*(1+cos(2./3*acos(-a)));}
inline double isco(double a){
 double z=1+cbrt(1-a*a)*(cbrt(1+a)+cbrt(1-a));
 double w=sqrt(3*a*a+z*z);
 return 3+w-copysign(sqrt((3-z)*(3+z+2*w)),a);
}
const double RP=horizon(A),RI=isco(A);
inline double omega(double r,double a=A){return 1/(r*sqrt(r)+a);}
inline double ut(double r,double a=A){
 return (r*sqrt(r)+a)/sqrt(r*r*r-3*r*r+2*a*r*sqrt(r));
}

// Exterior Boyer-Lindquist primitives. The trajectory crosses the horizon
// in advanced coordinates. Only external sources require these conversions.
inline double star(double r,double a=A){
 double d=sqrt(1-a*a),rp=1+d,rm=1-d;
 return r+(rp*log(r-rp)-rm*log(r-rm))/d;
}
inline double twist(double r,double a=A){
 double d=sqrt(1-a*a);
 return a/(2*d)*log((r-1-d)/(r-1+d));
}
struct Observer {
 double a,R,m,s,S,D,B,H,w,J,v;
 void place(double spin,double radius,double latitude,double blend){
  // Signed sine of colatitude keeps the basis continuous over a pole.
  a=spin;R=radius;m=sin(latitude);s=cos(latitude);
  S=R*R+a*a*m*m;D=R*R-2*R+a*a;B=R*R+a*a;
  H=B*B-a*a*D*s*s;w=2*a*R/H;
  // Radial Lorentz boost from the locally nonrotating frame. J is
  // lapse times gamma. For unit-energy zero-Lz infall J is exactly one.
  v=blend*sqrt(2*R*B/H);
  J=blend==1 ? 1:sqrt(S*D/(H*(1-v*v)));
 }
};

// n=(x,y,z) is a unit vector on the sphere in a frame with the radial
// azimuthal dragging removed. z=cos(theta). Its Cartesian ODE is regular
// on the polar axis. Primes use scaled Mino parameter increasing into
// the past. u=1/r. Delay is the decrease in advanced time V. drag is
// the additional azimuth in ingoing Kerr coordinates.
struct State {
 double u,x,y,z,du,dx,dy,dz,delay,drag;
};
inline State operator+(const State &p,const State &q){
 return {p.u+q.u,p.x+q.x,p.y+q.y,p.z+q.z,p.du+q.du,p.dx+q.dx,
         p.dy+q.dy,p.dz+q.dz,p.delay+q.delay,p.drag+q.drag};
}
inline State operator*(double h,const State &p){
 return {h*p.u,h*p.x,h*p.y,h*p.z,h*p.du,h*p.dx,h*p.dy,h*p.dz,h*p.delay,h*p.drag};
}
struct Path {
 double a,aa,E,L,Q,K,scale,e,l,q,k,b2,ae2;
 State launch(const Observer &o,double east,double north,double inward){
  // Future arriving photon, frequency one in camera tetrad. Reverse its
  // spatial evolution to look into the past. Keep the unscaled constants
  // for frequency shifts, including the frame dragging term omega Lz.
  a=o.a; aa=a*a;
  double h=sqrt(o.H/o.S);
  L=-h*o.s*east;
  E=o.J*(1-o.v*inward)+o.w*L;
  double pt=sqrt(o.S)*north;
  Q=pt*pt+o.m*o.m*(h*h*east*east-aa*E*E);
  K=Q+(L-a*E)*(L-a*E);
  // Condition the integration step near the radial axis and photon region.
  scale=sqrt(Q+L*L+(6+aa)*E*E+1.e-14);
  double inv=1/scale;
  e=E*inv;l=L*inv;q=Q*inv*inv;k=K*inv*inv;b2=q+l*l;ae2=aa*e*e;
  double u=1/o.R;
  return {u,o.s,0,o.m, sqrt(o.H)*o.J*(inward-o.v)*u*u*inv,
          -pt*o.m*inv,h*east*inv,pt*o.s*inv,0,0};
 }
 // Radial first integral:
 // (u')²=e²+(a²e²-q-l²)u²+2ku³-a²qu⁴.
 // Differentiation gives an ODE regular at both kinds of turning points.
 // Ingoing angular and time equations both need F=(P-dr/dλ)/Δ.
 // Rationalize near the future horizon, where P+dr/dλ is nonzero
 // for the rays reaching us from the exterior.
 inline State rhs(const State &p,bool outgoingClock)const{
  double u=p.u, z=p.z, u2=u*u, d=1-2*u+aa*u2;
  double b=1+aa*u2, P=b*e-a*l*u2;
  double F=p.du<0 && P>0 ? k*u2/(P-p.du):(P+p.du)/d;
  // When tracing inward from far away, evolve a retarded clock on
  // this step instead. The analytic primitive restores advanced time
  // at the endpoint without subtracting large numerical derivatives.
  double t=outgoingClock ? b*k/(P+p.du): b*F/u2;
  double m=-b2-2*ae2*z*z;
  return {p.du,p.dx,p.dy,p.dz,
          u*((ae2-b2)+u*(3*k-2*aa*q*u)),m*p.x,m*p.y,(m+ae2)*z,
          t+a*(l-a*e*(1-z*z)),a*(e-F)};
 }
 inline void step(State &p,double h)const{
  bool alt=p.du>0 && p.u<.18 && e>0;
  double old=p.u;
  State k1=rhs(p,alt),k2=rhs(p+(.5*h)*k1,alt);
  State k3=rhs(p+(.5*h)*k2,alt),k4=rhs(p+h*k3,alt);
  p=p+(h/6)*(k1+2.*(k2+k3)+k4);
  if(alt)p.delay+=2*(star(1/old,a)-star(1/p.u,a));
 }
};
}
