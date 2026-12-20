#pragma once
#include "beams.h"
#include "clouds.h"
#include <bit>
#ifdef __AVX2__
#include <immintrin.h>
#endif

namespace transfer {
using namespace rays;
using namespace clouds;
struct Column{
 float tau,lum;
 inline Column operator+(Column b)const{return {tau+b.tau,lum+b.lum};}
 inline Column operator*(float v)const{return {tau*v,lum*v};}
};
inline Column weighted(Column a,Column b,float w){
 return {a.tau+(b.tau-a.tau)*w,a.lum+(b.lum-a.lum)*w};
}
inline Column moment(const Cell &c,int j,float f){
 float a=c.v[0],x=c.v[j],y=c.v[j+1];
 return {a*a,x*x+(y*y-x*x)*f};
}
inline Column slice(int i,float angle,int h,float y,int j,float f){
 // Bilinear reconstruction of the co-moving angular kernel sums.
 // Every individual particle has been deposited in exactly one radial
 // cohort. The radial interpolation below supplies its finite extent.
 float v=angle*(1/DP);
 int k=int(floorf(v));float x=v-k;k%=NA;if(k<0)k+=NA;
 const Cell *a=&field[index(i,k,h)];
 const Cell *b=a+(k==NA-1?NZ*(1-NA):NZ);
 #ifdef __AVX2__
 // Load all four corners, select optical depth and the two
 // bracketing luminosities together, then decode in SIMD.
 const auto unpack=[&](const Cell *p){
  auto order=_mm_setr_epi8(0,j,j+1,-1,8,j+8,j+9,-1,-1,-1,-1,-1,-1,-1,-1,-1);
  auto bytes=_mm_shuffle_epi8(_mm_loadu_si128((const __m128i*)p),order);
  auto val=_mm256_cvtepi32_ps(_mm256_cvtepu8_epi32(bytes));
  return _mm256_mul_ps(val,val);
 };
 auto va=unpack(a),vb=unpack(b);
 auto vx=va+(vb-va)*_mm256_set1_ps(x);
 __m128 low=_mm256_castps256_ps128(vx),high=_mm256_extractf128_ps(vx,1);
 auto z=low+(high-low)*_mm_set1_ps(y);
 return {z[0],z[1]+f*(z[2]-z[1])};
 #else
 return weighted(weighted(moment(a[0],j,f),moment(a[1],j,f),y),
                 weighted(moment(b[0],j,f),moment(b[1],j,f),y),x);
 #endif
}
inline Column sample(int i,float phi,float t,int h,float y,float blur){
 const Band &r=bands[i];
 float time=t-r.star;
 float knot=clamp((time-START)/SPAN,0.f,KEYS-1.0001f);
 int j=int(knot);float f=smooth(knot-j);
 float a=phi-r.twist-r.w*time;
 // Two-point Gauss shutter integration of orbital drift where it
 // exceeds the angular mesh scale. Slower clouds need just one lookup.
 float offset=blur*r.w;
 if(offset>.0020f){
  auto p=slice(i,a+offset,h,y,j+1,f);
  auto q=slice(i,a-offset,h,y,j+1,f);
  Column m=(p+q)*.5f;
  if(offset<.0029f)m=weighted(slice(i,a,h,y,j+1,f),m,sm(.002f,.0029f,offset));
  return m;
 }
 return slice(i,a,h,y,j+1,f);
}
struct Pixel{
 V L;float T,E,Lz,inv;
};
inline V thermal(float heat){
 float h=sat(heat),blue=sm(.84f,1.42f,heat);
 return {1.f-.56f*blue,.011f+.78f*h*h-.11f*blue,
         .008f+.78f*sq(sq(h))*h+.73f*blue};
}
// Signed coordinate clipping against a small slab.
inline bool clip(float x,float d,float lo,float hi,float &a,float &b){
 if(x<lo&&x+d<lo)return false;
 if(x>hi&&x+d>hi)return false;
 if(abs(d)<1.e-10f)return true;
 float m=(lo-x)/d,n=(hi-x)/d;
 a=max(a,min(m,n));b=min(b,max(m,n));
 return b>a;
}
const float LOG_IN=logf(float(RI));
inline float logRadius(float u){
 // log(1/u/RI) in grid cells. Fifth-order atanh expansion on a
 // mantissa centered at one. Avoid libm in the volume inner loop.
 int word=std::bit_cast<int>(u),k=((word-0x3f3504f3)>>23);
 float f=std::bit_cast<float>(word-k*8388608);
 float b=(f-1)/(f+1),s=b*b;
 return (-k*.69314718f-2*b*(1+s*(1.f/3+s*.2f))-LOG_IN)/DLOG-.5f;
}
inline void integrate(Pixel &p,P a,P b,float ds,float blur){
 float lo=0,hi=1;
 P d=b-a;
 if(!clip(a.z,d.z,-.0785f,.0785f,lo,hi) ||
    !clip(a.u,d.u,1/OUT,1/float(RI),lo,hi))return;
 a=a+d*lo;d=d*(hi-lo);ds*=hi-lo;
 float u=a.u+d.u*.5f;
 if(u<=0)return;
 float mid=clamp(logRadius(u),0.f,NR-1.001f);
 int id=int(mid);
 Band r=bands[id],r1=bands[id+1];
 float t=mid-id;
 float w=mix(r.w,r1.w,t),ut=mix(r.ut,r1.ut,t);
 // nu_em / nu_camera for an emitter rotating at the local prograde
 // circular rate. Use the equatorial value in the supported layer.
 float nu=ut*(p.E-w*p.Lz);
 if(nu<=.012f)return;
 float g=1/nu;
 float azimuth=d.j-w*d.t;
 float radial=abs(d.u)/(u*DLOG);
 float stride=max(max(radial,abs(d.z)/DZ),abs(azimuth)/DP);
 float inv=1;
 float k=0,j=0;
 // Use exact integrated linear-basis weights along nearly radial
 // portions. This also avoids a changing integer sample count leaving
 // contour lines in the nearest, highly magnified gas.
 float blend=sm(2.1f,3.8f,radial)*sm(.96f,1.35f,radial/max(.001f,max(abs(d.z)/DZ,abs(azimuth)/DP)));
 if(blend>0){
  float x=logRadius(a.u),y=logRadius(a.u+d.u);
  float lower=min(x,y),upper=max(x,y);
  int first=max(0,int(floorf(lower))),end=min(NR-1,int(ceilf(upper)));
  float inverse=1.f/d.u;
  auto cdf=[](float x){
   if(x<=-1)return 0.f;
   if(x>=1)return 1.f;
   return x>0?1-.5f*sq(1-x):.5f*sq(1+x);
  };
  for(int i=first;i<=end;i++){
   float wgt=cdf(upper-i)-cdf(lower-i);
   float sd=sat((1/bands[i].r-a.u)*inverse);
   P c=a+d*sd;
   float height=c.z*(1/DZ)+(NZ*.5f-.5f);
   int h=int(height);
   Column m=sample(i,c.j,c.t,h,height-h,blur);
   k+=m.tau*wgt;j+=m.lum*wgt;
  }
  float scale=blend/(upper-lower);k*=scale;j*=scale;
 }
 if(blend<1){
  // Continuous final quadrature weight. Fully traversed intervals
  // have weight one. The last interval shrinks to zero at a knot.
  float steps=clamp(.65f*stride,1.f,96.f);
  inv=1.f/steps;
  P s=d*inv;
  for(int n=0;n<steps;n++){
   float wgt=min(1.f,steps-n);
   P c=a+s*(n+.5f*wgt);
   float r0=clamp(logRadius(c.u),0.f,NR-1.0001f);
   int i=(int)r0;
   float height=c.z*(1/DZ)+(NZ*.5f-.5f);
   int h=int(height);float y=height-h;
   Column m=weighted(sample(i,c.j,c.t,h,y,blur),sample(i+1,c.j,c.t,h,y,blur),r0-i);
   wgt*=inv*(1-blend);k+=m.tau*wgt;j+=m.lum*wgt;
  }
 }
 if(k<=0)return;
 // dl/r = (nu_em/nu_obs) Sigma d(lambda_Mino)/r. Average kappa
 // and source over this short path element, then integrate its
 // emission and attenuation before stepping farther into the past.
 float z=a.z+d.z*.5f;
 float tau=k*(KS/(255*255))*ds*p.inv*nu*(1+sq(float(A)*u*z))/u;
 float odd=tau*(1+tau*tau/60);
 float alpha=min(1.f,odd/(1+.5f*odd+.1f*tau*tau));
 float hot=min(40.f,(JS/KS)*j/k);
 float temp=mix(r.temp,r1.temp,t)*(.56f+.161f*sqrtf(hot))*sqrtf(g*sqrtf(g));
 float power=mix(r.power,r1.power,t)*sq(sq(g))*(.024f+hot);
 p.L+=thermal(temp)*(power*alpha*p.T);
 p.T*=1-alpha;
}
inline void apply(Pixel &p,Segment v,float blur){
 if(p.T<.001f)return;
 // At most half a longitudinal interval per transport slab. The
 // material quadrature inside each slab adapts to all three coordinates.
 integrate(p,v.p,v.m,.5f*STEP,blur);
 if(p.T>.001f)integrate(p,v.m,v.q,.5f*STEP,blur);
}
}
