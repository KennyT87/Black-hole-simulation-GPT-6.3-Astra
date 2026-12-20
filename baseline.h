#pragma once
#include "common.h"
// The particle generator from Lightfall III, retained for a numerical
// cross-section comparison alone. One distance here is 2 GM/c².
namespace baseline {
inline float starR(float r){return r+logf(r-1);}
// A cloud is a Lagrangian tracer. Its index is its permanent ID. The
// cloud has finite 3D extent, an orbit plane and a personal light curve.
constexpr int COUNT=1<<20, EPOCHS=10;
constexpr float SPAN=32.f;
struct Cloud{
 V A,B;                   // orthonormal directions in the tilted orbit plane
 float u,omega,rstar;      // inverse radius, frequency, tortoise coordinate
 float sigma,stretch,tau;  // transverse σ/r, longitudinal ratio, peak depth
 float power,heat,activity[EPOCHS];
};
vector<Cloud> gas(COUNT);

// Correlated changes in heating are sampled at the 3D particles, once
// per knot in their light curves. The cylindrical coordinates wrap with
// no seam. There is no 2D accretion texture. These are artistic emissivity
// fluctuations, not the result of a fluid or magnetic field calculation.
inline float fluctuations(float x,float phase,float y,float seed){
 float a=phase+1.53f*x+seed*.326f;
 float c=cosf(a),s=sinf(a);
 auto n=[&](float x,float k,float m,float seed,int oct){
  return fbm({k*x+seed,m*c+26.f+seed,m*s+3.f},oct,.56f);
 };
 float macro=n(x,6,2,17,4);
 float q=x+.023f*macro+.007f*n(x,22,10,53,3)+.12f*y;
 float lane=n(q,21,3.8,46,5);
 float w=q+.0086f*lane+.003f*n(x,68,16,190,3);
 float wisps=n(w,72,8,103,4);
 float grain=n(w,225,18,37,3);
 float knots=n(w,37,18,71,4);
 float arc=1-abs(sinf(w*194+2.25f*wisps+.7f*grain+3*a));
 return .57f*macro+.75f*lane+.69f*wisps+.44f*grain+.39f*knots+
        .52f*(arc-.36f)+.70f*sm(.36f,1.26f,knots+lane*.5f);
}

void initialize(){
 #pragma omp parallel for schedule(static)
 for(int i=0;i<COUNT;i++){
  Rng z{hash1(i+719u)};
  Cloud &p=gas[i];
  // Logarithmic stratification allocates more tracers per unit area to
  // the hot inner radii. Every circular orbit is outside the ISCO r=3.
  float x=logf(16.5f/3)*((i+z.r())/COUNT);
  float r=3*expf(x),u=p.u=1/r;
  p.rstar=starR(r);
  p.omega=u*sqrtf(.5f*u);
  float angle=TAU*z.r();
  float kind=z.r();
  float height=(.0125f+.009f*sm(4,13,r))*(kind<.072f?3.0f:1.f);
  V normal=unit({height*z.gauss(),1,height*z.gauss()});
  V a=unit(cross(normal,V(1,0,0))),b=cross(normal,a);
  p.A=a*cosf(angle)+b*sinf(angle);
  p.B=cross(normal,p.A);

  // The face-on integral through a cloud is τ. Orbital stretching makes
  // the same volume a longer column when seen along the direction of flow.
  bool spark=kind<.035f;
  p.sigma=spark ? .00064f+.00079f*z.r():.00195f+.00210f*z.r();
  p.stretch=spark?1.55f:2.f+2.6f*z.r();
  float outer=sm(16.501f,8.f,r),inner=sm(2.99995f,3.24f,r);
  float dust=expf(.58f*z.gauss()-.17f);
  p.tau=(spark?.18f:.048f)*outer*inner*dust;
  // A zero-torque Newtonian reference flux, normalized to unity at its
  // peak. Color, granularity and the fading edges are art-directed.
  float flux=17.6514f*27*u*u*u*(1-sqrtf(3*u));
  p.heat=sqrtf(sqrtf(max(0.f,flux)));
  p.power=flux*mix(.24f,1.f,sm(15,6,r))*(spark?6.75f:1.f)*(.69f+.45f*z.r());
  for(int j=0;j<EPOCHS;j++){
   float t=(j-2)*SPAN;
   float lat=p.A.y*cosf(p.omega*t)+p.B.y*sinf(p.omega*t);
   p.activity[j]=fluctuations(x,angle+p.omega*t,lat,j*7.397f);
  }
 }
}

}
