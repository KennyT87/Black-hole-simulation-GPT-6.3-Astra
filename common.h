#pragma once
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <string>
#include <array>
#include <omp.h>
using namespace std;
using uint = unsigned int;
constexpr float PI=3.14159265359f, TAU=2*PI, DEG=PI/180.f;

// Scalar helpers for powers, smooth clamping, transitions and interpolation.
inline float sq(float x){return x*x;}
inline float sat(float x){return min(1.f,max(0.f,x));}
inline float smooth(float x){x=sat(x);return x*x*(3-2*x);}
inline float sm(float a,float b,float x){return smooth((x-a)/(b-a));}
template<class T> inline T mix(T a,T b,float w){return a+(b-a)*w;}

// V holds either a spatial vector or linear RGB. Multiplication of two V values acts
// component by component. Use dot or cross for vector products.
struct V{
 float x,y,z;
 V()=default;
 constexpr V(float a):x(a),y(a),z(a){}
 constexpr V(float a,float b,float c):x(a),y(b),z(c){}
 V operator-()const{return V(-x,-y,-z);}
 V operator+(V v)const{return V(x+v.x,y+v.y,z+v.z);}
 V operator-(V v)const{return V(x-v.x,y-v.y,z-v.z);}
 V operator*(V v)const{return V(x*v.x,y*v.y,z*v.z);}
 V operator*(float s)const{return V(x*s,y*s,z*s);}
 V operator/(float s)const{return *this*(1.f/s);}
 V& operator+=(V v){return *this=*this+v;}
 V& operator*=(float s){return *this=*this*s;}
};
inline V operator*(float s,V a){return a*s;}

// Build and orient the radial, east and up basis. lnglat uses y as the vertical axis
// and zero longitude along positive z.
inline float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float len(V a){return sqrtf(dot(a,a));}
inline V unit(V a){return a*(1/sqrtf(dot(a,a)+1.e-24f));}
inline float luma(V a){return dot(a,{.2126,.7152,.0722});}
inline V lnglat(float lon,float lat){return V(cosf(lat)*sinf(lon),sinf(lat),cosf(lat)*cosf(lon));}
inline V rotX(V v,float t){return {v.x,cosf(t)*v.y-sinf(t)*v.z,sinf(t)*v.y+cosf(t)*v.z};}
inline V rotY(V v,float t){return {v.z*sinf(t)+v.x*cosf(t),v.y,v.z*cosf(t)-v.x*sinf(t)};}
inline V rotate(V v,V axis,float t){return v*cosf(t)+cross(axis,v)*sinf(t)+axis*(dot(axis,v)*(1-cosf(t)));}

// Integer hashing and a seeded generator keep the procedural fields repeatable.
inline uint hash1(uint h){h^=h>>16;h*=0x7feb352du;h^=h>>15;h*=0x846ca68bu;h^=h>>16;return h;}
inline float rand01(uint h){return (hash1(h)>>8)*(1.f/16777216);}
struct Rng {
 uint state;
 float r(){return rand01(state+=0x9e3779b9u);}
 float gauss(){return sqrtf(-2*logf(1.0000001f-r()))*cosf(TAU*r());}
};
inline float val(uint x,uint y,uint z){return 2.f*rand01(x*0x8da6b343u + y*0xd8163841u + z*0xcb1ab31fu)-1.f;}

// Smoothly interpolate random values at the eight corners of a lattice cell.
inline float noise(V p){
 int i=floorf(p.x),j=floorf(p.y),k=floorf(p.z);
 float u=smooth(p.x-i),v=smooth(p.y-j),w=smooth(p.z-k);
 auto plane=[&](int z){
  return mix(mix(val(i,j,z),val(i+1,j,z),u),mix(val(i,j+1,z),val(i+1,j+1,z),u),v);
 };
 return mix(plane(k),plane(k+1),w);
}

// Combine noise at increasing spatial frequencies. Rotate between octaves to reduce
// visible alignment with grid axes. warp makes a 3D displacement.
inline float fbm(V p,int oct,float gain=.52f){
 float v=0,a=1;
 for(int i=0;i<oct;i++){
  v+=noise(p)*a; a*=gain;
  p=V(.80f*p.x+.60f*p.z,.48f*p.x+.60f*p.y-.64f*p.z,-.36f*p.x+.80f*p.y+.48f*p.z)*2.035f+V(7.7f,25.9f,3.8f);
 }
 return v;
}
inline V warp(V p,int n,float g=.52f){return V(fbm(p,n,g),fbm(p+V(48,16,30),n,g),fbm(p+V(70,50,80),n,g));}

// Store or load binary buffers of known size for render caches.
template<class T>
void dump(const char* dest,const vector<T> &buf){
 FILE*f=fopen(dest,"wb");if(!f||fwrite(buf.data(),sizeof(T),buf.size(),f)!=buf.size())abort();fclose(f);
}
template<class T>
void readRaw(const char* src,vector<T>& buf){
 FILE*f=fopen(src,"rb");if(!f||fread(buf.data(),sizeof(T),buf.size(),f)!=buf.size()){fprintf(stderr,"Error loading %s\n",src);abort();}fclose(f);
}
