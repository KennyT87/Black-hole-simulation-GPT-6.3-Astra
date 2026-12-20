#pragma once
#include "render.h"

// Image processing after ray tracing. The following functions control a virtual
// camera's appearance. They do not determine light trajectories.
namespace film {
// Layer stores linear RGB. Clamp outside samples to the nearest edge pixel so
// glow from one edge cannot wrap onto the opposite edge.
struct Layer{
 int w,h;vector<V> data;
 void set(int a,int b){w=a;h=b;data.resize(w*h);}
 V &at(int x,int y){return data[min(h-1,max(0,y))*w+min(w-1,max(0,x))];}
};
Layer b[10];

// rgb is the final interleaved byte buffer. Only this buffer is written to PPM
// stills or to the clean video stream.
vector<unsigned char> rgb;
void optical(){
 // Multiscale airy glow. Accumulate separable eight-level low-pass pyramid.

 // Full HD uses eight reductions of the original. Swap the vector into level zero
 // without copying a full frame.
 int levels=H>920?8:(H>470?7:6);
 b[0].w=W;b[0].h=H;frame.swap(b[0].data);

 // Filter and downsample successively to spread bright features over different
 // distances on the sensor.
 for(int m=1;m<=levels;m++){
  Layer& p=b[m-1];Layer& out=b[m];out.set((p.w+1)/2,(p.h+1)/2);
  #pragma omp parallel for
  for(int y=0;y<out.h;y++)for(int x=0;x<out.w;x++){
   V s=0;

   // The separable filter uses weights [1,3,3,1] in both directions. Each row
   // accumulates horizontal weights and the outer sum weights the rows. Divide by
   // 8 × 8 to preserve constant colors.
   for(int j=-1;j<3;j++){
    V r=p.at(2*x-1,2*y+j)+p.at(2*x+2,2*y+j)+(p.at(2*x,2*y+j)+p.at(2*x+1,2*y+j))*3;
    s+=r*(j==0||j==1?3.f:1.f);
   }
   out.at(x,y)=s*(1.f/64.f);
  }
 }

 // Upsample from coarse to fine and combine the scales with artistic weights.
 float weight[]={.866f,.071f,.031f,.027f,.023f,.021f,.019f,.017f,.015f,.024f};
 for(int m=levels-1;m>=0;m--){
  Layer& p=b[m+1];Layer& out=b[m];
  #pragma omp parallel for
  for(int y=0;y<out.h;y++){
   int j=y/2,k=j+(y%2?1:-1);
   for(int x=0;x<out.w;x++){
    // Recover a coarser value at the finer grid using four neighbors with weights
    // [9,3,3,1]/16. Combine it with the local source and propagate toward level
    // zero.
    int i=x/2,l=i+(x%2?1:-1);
    V s=(p.at(i,j)*9.f+(p.at(l,j)+p.at(i,k))*3.f+p.at(l,k))*(1.f/16);
    V src=out.at(x,y);
    out.at(x,y)=src*weight[m]+s*(m==levels-1?weight[m+1]:1.f);
   }
  }
 }

 // Return the developed floating-point frame to the shared buffer.
 frame.swap(b[0].data);
}

// Compress the high dynamic range and convert a color channel to a display value
// before rounding.
inline float print(float x){
 // Subtract a small black level, apply a rational highlight shoulder, clamp, then
 // apply a square-root display transfer. This is the film's chosen look.
 x=max(x-.00073f,0.f);
 float y=x*(2.18f*x+.18f)/(x*(2.16f*x+.79f)+.22f);
 return 255.f*sqrtf(sat(y));
}
void develop(int index,float gain=1.f){
 optical();rgb.resize(W*H*3);
 #pragma omp parallel for
 for(int y=0;y<H;y++)for(int x=0;x<W;x++){
  int i=y*W+x;

  // Apply a subtle vignette and reduce saturation in intense highlights. Dither the
  // final eight-bit conversion to limit banding.

  // The squared distance to the middle of the film controls corner darkening. The
  // luma mixture gently desaturates very bright areas.
  float r=sq((x-W*.5f)*pixel)+sq((y-H*.5f)*pixel);
  V a=frame[i]*(1.f-.089f*r);
  float grey=luma(a);
  a=mix(a,V(grey),.07f*sm(2,8,grey));

  // Two coordinate- and frame-dependent hash values provide triangular dither.
  // Noise here is added in byte units. The gain parameter implements the fade
  // before quantization.
  float dither=.5f+.86f*(rand01(i+index*37391u)+rand01(i*7u+index*77601u)-1);
  auto code=[&](float v){return (unsigned char)clamp(print(v)*gain+dither,0.f,255.f);};

  // Store red, green and blue in adjacent bytes. render.cpp writes them in raster
  // order, starting at the top left.
  rgb[3*i]=code(a.x);rgb[3*i+1]=code(a.y);rgb[3*i+2]=code(a.z);
 }
}
}
