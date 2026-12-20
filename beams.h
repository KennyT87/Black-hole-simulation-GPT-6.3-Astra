#pragma once
#include "camera.h"

// Project a small bundle of null geodesics backward from the detector.
// Each endpoint stores u, mu, ingoing azimuth and advanced time. Cubic
// Hermite interpolation in scaled Mino time preserves turning points.
// Screen subdivision is separate from longitudinal ODE accuracy.
namespace rays {
using namespace gr;
constexpr double STEP=.082;
constexpr int MAXN=222;
struct P {
 float u,z,j,t;
 P operator+(P b)const{return {u+b.u,z+b.z,j+b.j,t+b.t};}
 P operator-(P b)const{return {u-b.u,z-b.z,j-b.j,t-b.t};}
 P operator*(float s)const{return {u*s,z*s,j*s,t*s};}
};
inline float wrap(float x){return x-TAU*nearbyintf(x/TAU);}
inline P aligned(P p,P ref){p.j=ref.j+wrap(p.j-ref.j);return p;}
struct Node{P pos,d;};
struct Trace{
 Node node[MAXN+1];int n;
 V sky;bool escapes;
 float E,L,inv;
 void run(const Camera &cam,double x,double y){
  Path b;State p=cam.ray(b,x,y);
  E=b.E;L=b.L;inv=1/b.scale;
  sky=0;escapes=false;
  constexpr double h=STEP;
  // Rays which enter the event horizon in the past-directed inward
  // sense are terminated. Outward ones can start inside the horizon.
  for(n=0;;n++){
   auto &v=node[n];
   v.pos.u=p.u;v.pos.z=p.z;
   v.d.u=h*p.du;v.d.z=h*p.dz;
   if(abs(p.z)<.225 && p.u<.61 && p.u>.001){
    auto d=b.rhs(p,false);
    v.pos.j=atan2(p.y,p.x)+p.drag+cam.az;
    v.pos.t=cam.clock-p.delay;
    v.d.j=h*(d.drag-b.l/(1-p.z*p.z));
    v.d.t=-h*d.delay;
   }else{
    v.pos.j=v.pos.t=v.d.j=v.d.t=0;
   }
   if(n==MAXN||p.u>1.16||(p.u>=1/RP&&p.du>=0))return;
   if(p.u<=0){
    // Interpolate the angular state to the zero of 1/r. A tiny
    // residual in the drag at infinity is second order in 1/r.
    double off=-p.u/p.du;
    double phi=p.drag+cam.az;
    double a=p.x+off*p.dx,c=p.y+off*p.dy;
    sky=unit({float(a*sin(phi)+c*cos(phi)),float(p.z+off*p.dz),float(a*cos(phi)-c*sin(phi))});
    escapes=true;return;
   }
   // Step doubling near the rapidly changing strong-field potential.
   // Constants are immutable. Never take a square root of the radial
   // potential to choose a sign at a turning point.
   if(p.u>.37 || (p.u>.24&&abs(p.du)>.21)){
    b.step(p,.5*h);b.step(p,.5*h);
   }else b.step(p,h);
  }
 }
};
// Interpolated samples of a Hermite interval at endpoints and midpoint.
struct Segment {P p,q,m;};
inline Segment segment(const Trace &a,int i){
 const Node &p=a.node[i],&q=a.node[i+1];
 P e=aligned(q.pos,p.pos);
 return {p.pos,e,(p.pos+e)*.5f+(p.d-q.d)*.125f};
}
inline Segment sub(Segment a,Segment b){
 float w=TAU*nearbyintf((a.p.j-b.p.j)/TAU);
 a.p.j-=w;a.q.j-=w;a.m.j-=w;
 return {a.p-b.p,a.q-b.q,a.m-b.m};
}
inline Segment slide(Segment a,Segment d,float t){
 return {a.p+d.p*t,a.q+d.q*t,a.m+d.m*t};
}
}
