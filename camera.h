#pragma once
#include "kerr.h"
#include "render.h"
constexpr int FPS=30,SECONDS=68,TOTAL=FPS*SECONDS;
constexpr double CROSS=67.55, JOIN=60., LAT=171.5*gr::PI_D/180;
struct Rain {
 // Integrate backward or forward from horizon crossing. Offsets in V
 // and ingoing azimuth are relative to the crossing. This is the
 // zero-angular-momentum congruence with E=1 and Carter Q=0.
 double r=gr::RP,t=0,phi=0;
 static double slope(double r){
  double m=sin(LAT);
  return -sqrt(2*r*(r*r+gr::A*gr::A))/(r*r+gr::A*gr::A*m*m);
 }
 void step(double d){
  constexpr double a=gr::A;
  double h=d*.5,k1=slope(r),r2=r+h*k1,k2=slope(r2),r3=r+h*k2,k3=slope(r3);
  double r4=r+d*k3,k4=slope(r4);
  auto advance=[&](double x,double dt){
   double b=x*x+a*a,w=b/(b+sqrt(2*x*b)),s=sin(LAT),S=x*x+a*a*s*s;
   t+=dt*(b*w-a*a*(1-s*s))/S;
   phi+=dt*a*(w-1)/S;
  };
  advance(r,d/6);advance(r2,d/3);advance(r3,d/3);advance(r4,d/6);
  r+=d/6*(k1+2*k2+2*k3+k4);
 }
 Rain(double tau=0){int n=1+int(abs(tau)*140);for(int i=0;i<n;i++)step(tau/n);}
};
// Match the survey at r=8. Bracket using the monotone proper duration.
const double RATE=[](){
 double a=0,b=20;
 for(int k=0;k<42;k++){double m=(a+b)*.5;if(Rain(-m).r>8)b=m;else a=m;}
 return .5*(a+b)/(CROSS-JOIN);
}();
const Rain joinRain((JOIN-CROSS)*RATE);
struct Camera:gr::Observer {
 double F,cx,cy,az,el,bank,clock,cr,sr;
 float exposure;
 void set(double sec){
  sec=min(sec,67.73);float t=sec;
  // Camera staging follows III. Radii here are in GM/c², not 2GM/c².
  double r=curve(t,{{-3,52},{0,46},{8,28.8},{15.5,20.9},{22,36},{28.5,85},{30,82},{37,30},{43,25.2},{48,19.6},{53,14.3},{57,10.16},{60,8},{64,5.84}});
  if(sec>57&&sec<60){
   double u=(sec-57)/3;
   r=10.16-2.16*u*u*(3-2*u)+3*u*(1-u)*(-.84*(1-u)-RATE*Rain::slope(8)*u);
  }
  F=curve(t,{{0,3.39},{7,2.83},{14,2.37},{20,2.76},{28.5,2.53},{33,3.26},{38,3.15},{44,2.32},{49,1.81},{54,1.62},{60,1.87},{64,1.58},{66,1.46},{67.85,1.64}});
  double ph=DEG*curve(t,{{-3,-26},{8,12},{15,57},{22,89},{30,127},{38,193},{44,228},{53,286},{60,309}});
  el=DEG*curve(t,{{-3,21},{0,12},{7,2.7},{9,2.05},{15.5,8},{22,39},{28,80},{32,110},{37,137},{43,167},{48,178.1},{50.9,183.9},{54,177.8},{57,174},{60,171.5}});
  bank=DEG*curve(t,{{-1,-9},{7,10},{15,-20},{24,-34},{30,-8},{37,22},{42,16},{49,-9},{56,20},{61,10},{67.9,-16}});
  cr=cos(bank);sr=sin(bank);
  cx=curve(t,{{0,-.08},{6,.33},{9,.18},{15,-.76},{20,-.61},{26,-.33},{31,.51},{37,.81},{42,.47},{49,-.28},{54,-.39},{60,.50},{64,.58},{66,.68},{67.85,.94}});
  cy=curve(t,{{0,-.093},{7,-.05},{16,-.16},{25,-.02},{34,.08},{42,.12},{50,.04},{54,.12},{60,.09},{65,0},{67.9,-.08}});
  exposure=curve(t,{{0,1.08},{7,.96},{16,.78},{22,.94},{29,1.63},{37,1.01},{46,.71},{52,.48},{57,.19},{60,.13},{62,.088},{64,.051},{66,.021},{67,.0075},{67.8,.0015}});
  constexpr double V0=338.;
  if(sec<JOIN){
   // Time-compressed sequence of local observing events. V moves with
   // the dolly. The survey is not one physical spacecraft worldline.
   double x=clamp((sec-50)/10.,0.,1.);
   double ease=10*(x*x*x*(1-.5*x)-.5);
   clock=V0+2*(gr::star(r)-gr::star(8))+5.65*(sec-60)+(2*RATE-5.65)*ease;
   az=ph+gr::twist(r);
  }else{
   Rain f((sec-CROSS)*RATE);
   r=f.r;clock=V0+f.t-joinRain.t;az=ph+gr::twist(8)+f.phi-joinRain.phi;
   el=LAT;
  }
  place(gr::A,r,el,sec>=60?1:sm(49,60,t));
 }
 gr::State ray(gr::Path &p,double x,double y)const{
  double X=(x-.5*W)*pixel-cx,Y=(.5*::H-y)*pixel-cy;
  double f=1/sqrt(X*X+Y*Y+F*F);
  return p.launch(*this,(X*cr+Y*sr)*f,(Y*cr-X*sr)*f,F*f);
 }
};
