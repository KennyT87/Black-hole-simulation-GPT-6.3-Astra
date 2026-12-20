// Optional seed search for trace.cpp. Trace the entire detector and
// find the Mino values where each ray crosses the chosen annulus.
// At fixed r, inversion of phi0 = phi_event - Omega t_event
// produces the center coordinates a matching catalog record needs.
#include "clouds.h"
#include "camera.h"
using namespace clouds;using namespace gr;
struct Hit {float x,y,s,z,phi,delay;};
int main(int argc,char**argv){
 W=1920;H=1080;pixel=1.f/540;
 Camera c;c.set((60+.5)/FPS);initBands();
 Band band=bands[atoi(argv[1])];int step=atoi(argv[2]);
 double target=1/band.r;
 vector<vector<Hit>> out(H);
 #pragma omp parallel for schedule(dynamic)
 for(int y=0;y<H;y+=step)for(int x=0;x<W;x+=step){
  Path b;State p=c.ray(b,x+.5,y+.5);
  double h=.065;
  for(int n=0;n<250;n++){
   State prev=p;b.step(p,h);
   if((prev.u-target)*(p.u-target)<=0){
    double lo=0,hi=h;
    State v;
    for(int k=0;k<11;k++){
     v=prev;
     double t=(lo+hi)*.5;b.step(v,t);
     if((prev.u-target)*(v.u-target)>0)lo=t;else hi=t;
    }
    if(abs(v.z)<.1){
     double phi=c.az+atan2(v.y,v.x)+v.drag-band.twist-band.w*(c.clock-v.delay-band.star);
     phi-=TAU*floor(phi/TAU);
     out[y].push_back({float(x),float(y),float(n*h+lo),float(v.z),float(phi),float(v.delay)});
    }
   }
   if((p.u<target&&p.du<0)||p.u>=1/RP)break;
  }
 }
 vector<Hit> all;for(auto &a:out)all.insert(all.end(),a.begin(),a.end());
 dump("hits.bin",all);
 printf("Camera %.5f %.5f %.5f, F=%.5f, center %.5f %.5f, r=%.6f %zu hits\n",c.R,c.az,c.el,c.F,W*.5+c.cx*540,H*.5-c.cy*540,band.r,all.size());
}
