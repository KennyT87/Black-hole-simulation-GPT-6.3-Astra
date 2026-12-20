// An intervention on the particle field. Trace rays A, B and C both with
// and without one cloud, leaving every other record fixed. This is a
// point-radiance diagnostic, not a resampled, tone-mapped detector pixel.
#include "medium.h"
#include <fstream>
#include <sstream>
using namespace transfer;
struct Measurement {double T,g,lum;};
struct Event {double x,y,s;};
Camera eye;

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
 ifstream in("trace.csv");
 string line;
 getline(in,line);
 getline(in,line);
 unsigned id=stoul(line.substr(0,line.find(','))),i=id/NP;
 vector<Particle> lineOfGas(NP);
 ifstream source("particles.bin",ios::binary);
 source.seekg(i*NP*sizeof(Particle));
 source.read((char*)lineOfGas.data(),NP*sizeof(Particle));
 assert(source&&lineOfGas[id%NP].id==id);
 Particle target=lineOfGas[id%NP];
 getline(in,line);
 vector<Event> events;
 while(getline(in,line)){
  replace(line.begin(),line.end(),',',' ');
  stringstream fields(line);
  char path;int sub;
  Event a;
  fields>>path>>sub>>a.x>>a.y>>a.s;
  if(sub==8)events.push_back(a);
 }
 assert(events.size()==3);
 printf("Particle %u, frame 60. Continuous point radiance, unfiltered by shutter or PSF.\n",id);
 printf("T is transmission from the emitter center to the camera, including half-cloud effects.\n");
 printf("g is observed / emitted frequency. L is disk luma before exposure and tone mapping.\n");
 // Compare point values at several longitudinal sampling rates. This
 // varies the segment count for transport and for RK4 at the same time.
 // Very fine sampling can hit roundoff in the single-precision volume.
 printf("Point quadrature test. Each base interval is split into N parts before its two half-slab steps.\n");
 printf("N        T_A          T_B           T_C            L_A            L_B           L_C\n");
 for(int n:{1,3,6,12,24,48,96,192,384,768}){
  Measurement table[3];
  for(int j=0;j<3;j++)table[j]=measure(events[j],target,n);
  printf("%2d ",n);
  for(auto a:table)printf(" %12.7g ",a.T);
  for(auto a:table)printf(" %12.7g ",a.lum);
  printf("\n");
 }
 vector<Measurement> full;
 for(Event a:events)full.push_back(measure(a,target,384));
 // Overwrite a single annulus in RAM with exactly one particle removed.
 // No file changes. All other contributions are deposited in the same order.
 lineOfGas[id%NP].opacity=0;
 Audit stats;
 deposit(i,lineOfGas.data(),stats);
 assert(stats.positive==NP-1);
 for(int j=0;j<3;j++){
  auto m=full[j],n=measure(events[j],target,384);
  printf("%c g=%.6f  T_full=%.8g T_without=%.8g  L_full=%.8g L_without=%.8g  signed change=%+.6g\n",
   'A'+j,m.g,m.T,n.T,m.lum,n.lum,m.lum-n.lum);
 }
 printf("A particle can obscure hotter gas. The signed change includes emission and foreground attenuation.\n");
}
