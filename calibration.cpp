// Compare kernel normalization, with all distances expressed in GM/c².
// Flat, face-on surface integrals of the intrinsic source. A calibration
// diagnostic, not a measurement of radiated luminosity at infinity.
#include "clouds.h"
#include "baseline.h"
struct Integral{
 double area=0, depth=0, light=0;
 void add(double r,double w,double L){
  depth+=w;
  area+=2*gr::PI_D*r*r*w;
  light+=2*gr::PI_D*r*r*w*L;
 }
 void summary(double ratio,long n){
  printf(" annular depth=%.12g  area integral=%.12g  column-weighted source=%.12g  area per cloud=%.12g\n",
         depth/log(ratio),area,light,area/n);
 }
};
int main(){
 baseline::initialize();
 clouds::initBands();
 Integral old,cur;
 for(auto &p:baseline::gas){
  // The unfiltered projected Gaussian integrates to 2 pi sigma² stretch.
  double w=p.sigma*p.sigma*p.stretch*p.tau;
  for(float a:p.activity){
   double hot=exp(1.46*a-.31);
   old.add(2./p.u,w*min(2.4,.48+.52*sqrt(hot))/baseline::EPOCHS,p.power*(.046+1.66*min(30.,hot)));
  }
 }
 vector<clouds::Particle> catalog(clouds::N);
 readRaw("particles.bin",catalog);
 for(auto &p:catalog){
  // Integrate over z, phi and log radius. The tent's area equals DLOG.
  double w=p.radial*p.opacity*p.width/sqrt(2*gr::PI_D);
  double b=clouds::bands[p.id/clouds::NP].power;
  for(float lum:p.brightness)cur.add(p.r,w/clouds::KEYS,b*(.024+min(40.f,lum)));
 }
 printf("Optically thin proxy in the disk chart, time average over heating knots\n");
 printf("III");old.summary(33./6,baseline::COUNT);
 printf("IV ");cur.summary(clouds::OUT/gr::RI,clouds::N);
 printf("IV/III face-on area integral %.12g, intrinsic source proxy %.12g\n",cur.area/old.area,cur.light/old.light);
 printf("Excludes relativistic transfer, overlap, resolution, clipping by foreground clouds, and camera grade.\n");
}
