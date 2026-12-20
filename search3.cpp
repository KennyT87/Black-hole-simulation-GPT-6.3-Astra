// Exploratory selection, not an unbiased sample of magnifications.
// Rank triples by a proxy for detectability based on transmission,
// g^4 and the brightness of this particular cloud. Require separated
// image positions. Failures on other branches are discarded.
// Find three emission events from a single moving cloud at one camera
// event. Only the numerical geodesic and the particle record are inputs.
// The continuous detector coordinate (x,y) has pixel center (i+0.5,j+0.5).
#include "clouds.h"
#include "beams.h"
using namespace gr;
using namespace clouds;
using Point=array<double,3>;
Camera observer;
Particle target;
double extra;
Point residual(Point p,int refine){
 Path ray;
 State v=observer.ray(ray,p[0],p[1]);
 // Same longitudinal step criterion as the renderer, fractionally
 // trimmed at the trial emission time. refine>1 is a convergence test.
 double left=p[2];
 for(int i=0;i<rays::MAXN && left>0;i++){
  double dt=min(left,rays::STEP);
  int steps=refine*(v.u>.37 || (v.u>.24&&abs(v.du)>.21)?2:1);
  for(int j=0;j<steps;j++)ray.step(v,dt/steps);
  left-=dt;
  if(v.u>1/RP || v.u<0)return {9,9,9};
 }
 double time=observer.clock-v.delay-star(target.r);
 double phi=observer.az+atan2(v.y,v.x)+v.drag-twist(target.r);
 extra=v.delay;
 return {v.u*target.r-1,v.z-target.mu,remainder(phi-target.phi-target.omega*time,2*PI_D)};
}
double norm(Point q){return sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]);}
Point shoot(Point p,int ref){
 for(int iter=0;iter<24;iter++){
  auto e=residual(p,ref);
  if(norm(e)<2.e-10)return p;
  double M[3][4];
  for(int j=0;j<3;j++){
   auto x=p,y=p;
   double delta=j==2?1.e-6:1.e-4;
   x[j]+=delta;y[j]-=delta;
   auto r=residual(x,ref),s=residual(y,ref);
   for(int i=0;i<3;i++)M[i][j]=(r[i]-s[i])/(2*delta);
   M[j][3]=-e[j];
  }
  for(int j=0;j<3;j++){
   for(int i=j+1;i<3;i++)if(abs(M[i][j])>abs(M[j][j]))swap(M[i],M[j]);
   double d=M[j][j];if(abs(d)<1.e-14)throw 1;
   for(int k=j;k<=3;k++)M[j][k]/=d;
   for(int i=0;i<3;i++)if(i!=j){
    double t=M[i][j];
    for(int k=j;k<=3;k++)M[i][k]-=t*M[j][k];
   }
  }
  double scale=1;bool ok=false;
  for(int it=0;it<25;it++){
   auto q=p;
   for(int i=0;i<3;i++)q[i]+=scale*M[i][3];
   if(norm(residual(q,ref))<norm(e)){p=q;ok=true;break;}
   scale*=.5;
  }
  if(!ok)throw 1;
 }
 throw 1;
}
#include <iostream>
// An intervention on the particle field. Trace rays A, B and C both with
// and without one cloud, leaving every other record fixed. This is a
// point-radiance diagnostic, not a resampled, tone-mapped detector pixel.
#include "medium.h"
#include <fstream>
#include <sstream>
using namespace transfer;
struct Measurement {double T,g,lum;};
struct Event {double x,y,s;};
Camera &eye=observer;

// Integrate from the camera to the cloud center, including part of its
// own opacity. Subdivide the Mino interval more finely to estimate T.
// Use the actual transfer code. There is no sky, shutter or exposure.
Measurement measure(Event a,const Particle& p,int finer){
 Path b;
 State r=eye.ray(b,a.x,a.y);
 Pixel px{0,1,float(b.E),float(b.L),float(1/b.scale)};
 auto point=[&](){
  return P{float(r.u),float(r.z),float(eye.az+r.drag+atan2(r.y,r.x)),float(eye.clock-r.delay)};
 };
 double s=0;
 int n=0;
 float center=-1;
 double step=STEP/finer;
 while(n++<MAXN*finer){
  if(r.u<=0 || (r.u>=1/RP && r.du>=0))break;
  // Divide exactly at the solved Mino value. In a separate fine
  // integration there can be small residual offsets from the center.
  if(center<0&&s>=a.s-1e-12)center=px.T;
  double h=center<0?min(a.s-s,step):step;
  P A=point();
  b.step(r,.5*h);
  P M=aligned(point(),A);
  b.step(r,.5*h);
  P B=aligned(point(),M);
  if(min(A.u,B.u)>0){
   if(px.T>.000001f)integrate(px,A,M,.5*h,0);
   if(px.T>.000001f)integrate(px,M,B,.5*h,0);
  }
  s+=h;
 }
 assert(center>=0);
 return {center,1/(gr::ut(p.r)*(b.E-p.omega*b.L)),luma(px.L)};
}
int main(){
 W=1920;H=1080;pixel=1.f/540;
 eye.set(60.5/30);
 load();
 ifstream inp("particles.bin",ios::binary);
 unsigned id;
 while(cin>>id){
  Point seeds[3];
  for(auto &t:seeds)cin>>t[0]>>t[1]>>t[2];
  inp.seekg(id*sizeof(Particle));inp.read((char*)&target,sizeof(Particle));
  try{
   double score=0,trans[3],g[3],d0=-1;
   for(int j=2;j>=0;j--){
    auto t=seeds[j]=shoot(seeds[j],1);
    if(!(t[0]>35&&t[0]<1880&&t[1]>40&&t[1]<1040))throw 1;
    auto meas=measure({t[0],t[1],t[2]},target,3);
    if(meas.T<.002||!isfinite(meas.T))throw 1;
    trans[j]=meas.T;g[j]=meas.g;
    if(j<2 && extra>d0-1)throw 1;
    d0=extra;
    float tm=eye.clock-extra-star(target.r);
    double f=smooth((tm-START)/SPAN);
    double bright=target.brightness[0]+(target.brightness[1]-target.brightness[0])*f;
    score+=log(meas.T*pow(meas.g,4)*target.opacity*bright);
    for(int k=j+1;k<3;k++)if(hypot(t[0]-seeds[k][0],t[1]-seeds[k][1])<110)throw 1;
   }
   for(auto &s:seeds)shoot(s,8);
   printf("%.6f  %u  ",score,id);
   for(auto t:seeds)printf("%.5f %.5f %.8f  ",t[0],t[1],t[2]);
   for(double v:trans)printf(" %.5g",v);
   puts("");fflush(stdout);
  }catch(...){}
 }
}
