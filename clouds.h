#pragma once
#include "kerr.h"
#include "heating.h"

// Individual finite volumes. A linear radial tent, Gaussian vertical and
// azimuthal profiles. At fixed i each center follows phi=phi0+Omega_i*t.
// Radial cohorts permit exact rigid advection of the sum in the material
// frame without shearing the individual kernels. Widths are fractional
// (log r), angular (phi) and vertical (mu=cos theta).
namespace clouds {
constexpr int N=5*(1<<20), NR=640, NP=8192, NA=1536, NZ=64, KEYS=7;
static_assert(N==NR*NP);
// Normalize the intrinsic, optically thin column-weighted source in the
// same chart units as III. See calibration.cpp for the comparison.
constexpr float SOURCE_SCALE=2.2410446f;
constexpr float OUT=32.5f, SPAN=68, START=-46;
const float DLOG=log(OUT/gr::RI)/NR;
constexpr float DZ=.0025f,DP=TAU/NA;
struct Particle {
 uint32_t id;
 float r,phi,mu,omega,radial,width,height,opacity,brightness[KEYS];
 // Cartesian center in the auxiliary spherical BL coordinate chart.
 V at(float t)const{
  float a=phi+omega*t,h=sqrtf(1-mu*mu);
  return r*V(h*cosf(a),h*sinf(a),mu);
 }
};
struct Band {float r,w,ut,star,twist,temp,power;};
Band bands[NR];
void initBands(){
 for(int i=0;i<NR;i++){
  double r=gr::RI*exp((i+.5)*DLOG);
  // Zero-torque Newtonian reference flux vanishes at the Kerr ISCO.
  // The broader component keeps outer lanes luminous. This is a color
  // grade and a heating prescription rather than a stress tensor.
  float z=gr::RI/r;
  float flux=17.6514*z*z*z*(1-sqrt(z));
  float broad=powf(z,.83f)*sm(1,.63f,z)*sm(OUT,11,r);
  float power=(.84f*flux+.79f*broad)*mix(.15f,1.f,sm(30,11,r));
  bands[i]={(float)r,(float)gr::omega(r),(float)gr::ut(r),(float)gr::star(r),
            (float)gr::twist(r),powf(.72f*flux+.67f*broad,.25f),power*SOURCE_SCALE};
 }
}
inline Particle make(int i,int h){
 uint id=i*NP+h;
 Rng g{hash1(id+689517u)};
 Particle p{};
 Band b=bands[i];
 p.id=id;p.r=b.r;p.omega=b.w;
 p.radial=DLOG;
 p.phi=(h+g.r())*(TAU/NP);
 float kind=g.r();
 bool spark=kind<.039f;
 float tilt=(.0123f+.0075f*sm(7,29,p.r))*(kind<.061f?2.55f:1.f);
 // Fixed latitude represents a pressure-supported layer. Gas higher
 // than the midplane shares the equatorial circular angular velocity.
 float z;
 do{z=g.gauss()*tilt;}while(abs(z)>.070f);
 p.mu=z+.002f*sinf(3*p.phi+17*i*DLOG);
 p.width=spark?.0027f+.00112f*g.r():.0034f+.0033f*g.r();
 p.height=spark?.00165f+.00072f*g.r():.00153f+.00112f*g.r();
 float grain=expf(.54f*g.gauss()-.1458f);
 // Total integrated face-on cross section per annulus is fixed by
 // NP * opacity * width / sqrt(2*pi). Extra resolution goes into
 // narrower clouds, rather than a fivefold change of column density.
 float edge=sm(float(gr::RI),float(gr::RI+.32),p.r)*sm(OUT,12,p.r);
 // A linear radial correction matches two moments of the III catalog.
 // Use its log-radius mean depth and its area-weighted integral.
 p.opacity=edge*grain*(spark?.084f:.0395f)*(1.0245784f+.02940325f*p.r);
 float factor=(spark?4.7f:1.f)*(.70f+.53f*g.r());
 for(int j=0;j<KEYS;j++){
  float t=START+SPAN*j;
  float fluct=fluctuations(logf(p.r/5.8f),p.phi+p.omega*t,p.mu,j*7.397f);
  p.brightness[j]=factor*(.046f+1.57f*min(28.f,expf(1.59f*fluct-.23f)));
 }
 return p;
}

// A finite volume acceleration structure. A cell holds the two local
// particle moments sum(kappa) and sum(kappa*L) at each heating knot.
// The radial basis functions are evaluated along the ray. No image
// of the disk, front surface or line-of-sight opacity is baked here.
struct Cell {uint8_t v[8];};
struct Moments {float d[8];};
constexpr int CELLS=NR*NA*NZ;
static_assert(sizeof(Cell)==8);
vector<Cell> field;
constexpr float KS=224.f, JS=4608.f;
inline int index(int i,int x,int y){return (i*NA+x)*NZ+y;}
inline uint8_t pack(float x,float s){
 return (uint8_t)min(255.f,.5f+255*sqrtf(x/s));
}
inline void load(){
 initBands();field.resize(CELLS);readRaw("volume.bin",field);
}
struct Audit {
 long long ids=0,stamped=0,positive=0,lit=0,nonzero=0,saturated=0;
 double cross=0;
};
void deposit(int i,const Particle *list,Audit &a){
 vector<Moments> buf(NA*NZ);
 for(int h=0;h<NP;h++){
  auto &p=list[h];a.ids+=p.id==i*NP+h;
  a.positive+=p.opacity>0&&p.radial>0&&p.height>0&&p.width>0;
  a.cross+=p.opacity*p.width/sqrt(2*PI);
  float x=p.phi/DP,y=p.mu/DZ+NZ*.5f-.5f;
  float sx=p.width/DP,sy=p.height/DZ;
  // Deposit a compact, normalized particle kernel. Integrating across
  // the vertical direction gives its peak column opacity. Normalize on
  // this actual mesh so even the smallest sparks retain their weights.
  int x0=ceilf(x-3.1f*sx),x1=floorf(x+3.1f*sx);
  int y0=max(0,int(ceilf(y-3.1f*sy))),y1=min(NZ-1,int(y+3.1f*sy));
  float wx[16],wy[16],tx=0,ty=0;
  for(int j=x0;j<=x1;j++)tx+=wx[j-x0]=expf(-.5f*sq((j-x)/sx));
  for(int j=y0;j<=y1;j++)ty+=wy[j-y0]=expf(-.5f*sq((j-y)/sy));
  float w=p.opacity*sx*sqrtf(2*PI)/(DZ*tx*ty);
  a.stamped+=(tx*ty*w>0);
  float m[8]={1};
  for(int j=0;j<KEYS;j++)m[j+1]=p.brightness[j];
  a.lit+=*min_element(m+1,m+8)>0;
  for(int j=x0;j<=x1;j++)for(int k=y0;k<=y1;k++){
   Moments &v=buf[((j+NA)%NA)*NZ+k];
   float q=w*wx[j-x0]*wy[k-y0];
   #pragma omp simd
   for(int n=0;n<8;n++)v.d[n]+=q*m[n];
  }
 }
 for(int j=0;j<NA*NZ;j++){
  auto &m=buf[j];Cell &c=field[i*NA*NZ+j];a.nonzero+=m.d[0]>0;
  for(int n=0;n<8;n++){
   float sc=n==0?KS:JS;
   a.saturated+=m.d[n]>sc;c.v[n]=pack(m.d[n],sc);
  }
  // In tenuous outskirts retain sub-quantum positive coefficients.
  if(m.d[0]>0&&c.v[0]==0)c.v[0]=1;
 }
}
}
