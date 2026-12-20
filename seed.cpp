#include "clouds.h"
using namespace clouds;
int main(){
 initBands();
 vector<Particle> gas(N);
 field.resize(CELLS);
 vector<Audit> stats(NR);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<NR;i++){
  for(int h=0;h<NP;h++)gas[i*NP+h]=make(i,h);
  deposit(i,&gas[i*NP],stats[i]);
 }
 long long count=0,sat=0,cells=0;
 double cross=0;
 for(auto &a:stats){
  assert(a.ids==NP&&a.stamped==NP&&a.positive==NP&&a.lit==NP);
  count+=a.stamped;sat+=a.saturated;cells+=a.nonzero;cross+=a.cross;
 }
 printf("%d IDs checked, %lld positive kernel deposits, %lld nonempty volume nodes\n",N,count,cells);
 printf("Radial cohorts %d, particles per cohort %d, mean face-on column %.6f\n",NR,NP,cross/NR);
 printf("Saturated moments %lld of %d. Particle bytes %zu. Acceleration cache %zu bytes\n",sat,8*CELLS,gas.size()*sizeof(Particle),field.size()*sizeof(Cell));
 dump("particles.bin",gas);dump("volume.bin",field);
}
