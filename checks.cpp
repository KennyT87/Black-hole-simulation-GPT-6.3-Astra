// Numerical checks for Lightfall IV. Do not copy launch constants back
// as measurements. Recover k from the evolved trajectory, contract the
// ingoing Kerr metric, and reconstruct E, axial L and the Carter constant.
#include "beams.h"
#include <iomanip>
#include <iostream>
using namespace gr;
using namespace std;

struct Error{
 double E=0,L=0,Q=0,null=0,absolute=0,unit=0;
 int n=0;
};
double root(double lo,double hi,auto f){
 for(int i=0;i<80;i++){
  double m=.5*(lo+hi);
  if(f(m)*f(lo)>0)lo=m;else hi=m;
 }
 return .5*(lo+hi);
}
inline double sqr(double a){return a*a;}
void measure(Error &err,const Path &b,const State &p){
 // Fourth-order central finite differences using four extra local
 // integration points. This probe spacing is independent of the
 // accumulated trajectory's RK step. Sample on both sides of r+.
 auto nearby=[&](double d){
  State x=p;
  b.step(x,d);return x;
 };
 constexpr double h=.00016;
 auto x0=nearby(-2*h),x1=nearby(-h),x2=nearby(h),x3=nearby(2*h);
 auto diff=[&](auto field){return ((x0.*field-x3.*field)+8*(x2.*field-x1.*field))/(12*h);};
 double a=b.a,r=1/p.u,m=p.z,s2=1-m*m;
 if(s2<1.e-7)return;
 double S=r*r+a*a*m*m,B=r*r+a*a,D=B-2*r,H=B*B-a*a*D*s2;
 // Future-directed photon. Backward propagation decreases V, so its
 // stored positive delay has the sign of future k^V.
 double f=b.scale/S;
 double kv=f*diff(&State::delay),kr=f*r*r*diff(&State::u);
 double kt=f*diff(&State::z)/sqrt(s2);
 double kj=-f*(diff(&State::drag)+(p.x*diff(&State::y)-p.y*diff(&State::x))/(p.x*p.x+p.y*p.y));
 double gv=2*r/S-1,gvj=-2*r*a*s2/S,grj=-a*s2,gjj=H*s2/S;
 double E=-(gv*kv+kr+gvj*kj),L=gvj*kv+grj*kr+gjj*kj;
 double Q=sqr(S*kt)+m*m*(sqr(L)/s2-a*a*sqr(E));
 double terms[]={gv*kv*kv,2*kv*kr,2*gvj*kv*kj,2*grj*kr*kj,S*kt*kt,gjj*kj*kj};
 double g=0,den=0;for(double v:terms){g+=v;den+=abs(v);}
 err.E=max(err.E,abs(E-b.E));err.L=max(err.L,abs(L-b.L));err.Q=max(err.Q,abs(Q-b.Q));
 err.null=max(err.null,abs(g)/den);err.absolute=max(err.absolute,abs(g));
 err.unit=max(err.unit,abs(p.x*p.x+p.y*p.y+p.z*p.z-1));
 err.n++;
}
int main(){
 printf("Lightfall IV  |  trajectory validation  |  double precision\n");
 printf("GM/c^2 %.8f km   GM/c^3 %.10f s\n",KM,UNIT);
 // Bracket independent algebraic equations, including the radial
 // epicyclic stability boundary. Positive a denotes co-rotation.
 double rn=root(1,2,[](double r){return r*r-2*r+A*A;});
 double in=root(RP+1.e-5,8,[](double r){return r*r-6*r+8*A*sqrt(r)-3*A*A;});
 double pro=root(RP,3,[](double r){return r*r-3*r+2*A*sqrt(r);});
 double ret=root(3,5,[](double r){return r*r-3*r-2*A*sqrt(r);});
 printf("             formula / root solve / absolute difference   [GM/c^2]\n");
 auto compare=[](const char* title,double a,double b){
  printf("%12s   %.12f  %.12f  %.4e\n",title,a,b,abs(a-b));assert(abs(a-b)<1.e-11);
 };
 compare("outer r+",RP,rn);compare("prograde ISCO",RI,in);
 compare("photon +",photon(A),pro);compare("photon -",photon(-A),ret);
 printf("Horizon %.3f km   ISCO %.3f km   equatorial static limit %.6f M\n",RP*KM,RI*KM,ergo(A,0));
 printf("ISCO period (distant clock) %.7f s, Omega %.10f /M\n",2*PI_D*UNIT/omega(RI),omega(RI));
 printf("Infall proper duration %.8f s, boost E=1, Lz=Q=0\n",UNIT*RATE*(CROSS-JOIN));
 // Ingoing metric test for the falling observer. E and Lz follow
 // from the covariant components. Evaluate before, on and inside r+.
 double observer_error=0;
 for(double sec:{60.,63.,66.,67.3,CROSS,67.64,67.71}){
  Camera c;c.set(sec);
  double r=c.R,R=1.e-5;
  Rain f((sec-CROSS)*RATE);f.step(R);
  Rain g((sec-CROSS)*RATE);g.step(-R);
  double kv=(f.t-g.t)/(2*R),kr=(f.r-g.r)/(2*R),kj=(f.phi-g.phi)/(2*R);
  double gv=2*r/c.S-1,gvj=-2*r*A*c.s*c.s/c.S,grj=-A*c.s*c.s,gjj=c.H*c.s*c.s/c.S;
  double E=-(gv*kv+kr+gvj*kj),L=gvj*kv+grj*kr+gjj*kj;
  double norm=-E*kv+(kv+grj*kj)*kr+L*kj;
  observer_error=max({observer_error,abs(E-1),abs(L),abs(norm+1)});
  if(sec==CROSS)assert(abs(r-RP)<1.e-10);
  printf("Observer  %7.3f film s, r=%11.8f   E=%.8f  Lz=% .3e  norm=% .9f\n",sec,r,E,L,norm);
 }
 assert(observer_error<1.e-6);
 printf("Max observer absolute error %.6g\n",observer_error);
 W=1920;H=1080;pixel=1.f/540;
 struct Test {int frame; double x,y;};
 Test tests[]={{60,220,440},{60,570,430},{60,940,191},{60,1095,456},{410,1251,790},
   {855,747,318},{1220,1255,230},{1500,1250,525},{1755,890,380},{1880,1530,381},
   {1960,1408,591},{2026,1858,970},{2028,1800,107}};
 printf("Invariant checks (%zu rays, up to 6.56 scaled Mino units per ray)\n",size(tests));
 printf("Refine   samples     max|dE|      max|dLz|     max|dQ|      max|gkk|    max|gkk|/sum  max||n|²-1|\n");
 for(int z:{1,2,4,8}){
  Error e;
  for(auto t:tests){
   Camera c;c.set((t.frame+.5)/FPS);Path b;
   State p=c.ray(b,t.x,t.y);
   for(int i=0;i<81;i++){
    if(p.u<.013 || (p.u>=1/RP&&p.du>=0))break;
    measure(e,b,p);
    int parts=z*(p.u>.37 || (p.u>.24&&abs(p.du)>.21)?2:1);
    for(int j=0;j<parts;j++)b.step(p,rays::STEP/parts);
   }
  }
  printf("%d         %4d     %.5e  %.5e  %.5e  %.5e  %.5e  %.5e\n",z,e.n,e.E,e.L,e.Q,e.absolute,e.null,e.unit);
  if(z==8)assert(e.null<1.e-5&&e.E<1.e-4);
 }
 // Fixed arc convergence against a reference integration. Errors are
 // in the actual 10-component state at a common parameter, not pixels.
 Camera cam;cam.set(2.01666666667);
 Path b;State p0=cam.ray(b,631.25,382.75);
 auto solve=[&](int factor){
  State p=p0;
  for(int j=0;j<36*factor;j++)b.step(p,rays::STEP/factor);
  return p;
 };
 State ref=solve(64);
 printf("Endpoint errors for frame 60, x=631.25 y=382.75. Reference step h/64\n");
 double prev=0;
 for(int f:{1,2,4,8}){
  State q=solve(f);
  double err=max({abs(q.u-ref.u),abs(q.x-ref.x),abs(q.y-ref.y),abs(q.z-ref.z)});
  printf("h/%d   max(|du|,|dn_i|)=%.6e  |dV|=%.6e M  ratio %.4f\n",f,err,abs(q.delay-ref.delay),prev/err);
  prev=err;
 }
 // Zero spin. The angular vector must follow a great circle and
 // u(phi) must solve the Schwarzschild Binet equation u''=3u²-u
 // independently in an orbital plane.
 assert(horizon(0)==2 && abs(isco(0)-6)<1.e-13 && abs(photon(0)-3)<1.e-13);
 Observer o;o.place(0,30,.19,0);
 Path zero;State z=zero.launch(o,.22,.07,sqrt(1-.22*.22-.07*.07));
 double l=sqrt(zero.b2);
 double u=z.u,w=z.du/l,dx=z.dx,dy=z.dy,dz=z.dz,x=z.x,y=z.y,zz=z.z;
 double maxdu=0,maxdn=0;
 for(int i=0;i<64;i++){
  double t=i*rays::STEP*l;
  if(u<0)break;
  maxdu=max(maxdu,abs(z.u-u));
  maxdn=max({maxdn,abs(z.x-x*cos(t)-dx*sin(t)/l),abs(z.y-y*cos(t)-dy*sin(t)/l),abs(z.z-zz*cos(t)-dz*sin(t)/l)});
  zero.step(z,rays::STEP);
  // High resolution leapfrog for the independent planar solution.
  double h=l*rays::STEP/512;
  for(int n=0;n<512;n++){
   w+=.5*h*(3*u*u-u);u+=h*w;w+=.5*h*(3*u*u-u);
  }
 }
 printf("a=0 test   r+=2  r_ph=3  ISCO=6    max|du|=%.6e   max|dn_i|=%.6e   |drag|=%.6e\n",maxdu,maxdn,abs(z.drag));
 assert(maxdu<1.e-5 && maxdn<1.e-5 && abs(z.drag)<1.e-12);
 printf("Checks passed. Errors describe these samples only.\n");
}
