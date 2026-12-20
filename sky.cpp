// Bake only the procedural stellar background. The moving gas is in particles.h.
#include "common.h"
constexpr int SW=8192, SH=SW/2;
struct Cloud {V light;float stars;};

// The galactic background includes a small volume calculation. It is separate from
// the particle disk.
// Integrate emissivity and extinction through a ragged galactic plane.
Cloud nebula(V n) {
 // Project the viewing direction onto directions chosen for the galaxy. Warp the
 // coordinates with noise, then define a central glow and a broad belt.
 V p=unit(V(.34f,.93f,-.02f)),k=unit(V(.36,.085,1)),a=cross(p,k);
 float X=dot(n,a), Y=dot(n,p), Z=dot(n,k);
 V r=V(X,Y,Z);
 V q=r+.08f*warp(r*3.2f+1,5);
 float h=q.y-.075f+.029f*noise(q*4.5f)+.04f*abs(q.x);
 float core=expf(-sq((q.x-.11f)/.48f)-sq((h+.055f)/.16f)-sq((Z-1)*3));
 float belt=expf(-abs(h)*7.f);
 float wide=expf(-abs(h)*2.8f);

 // Fractal noise splits the light into knots and shifts the local tint. The constants
 // in the colors are visual choices.
 float knots=sat(.49f+.36f*fbm(q*13+1,8,.61f));
 float outer=sm(.02f,1.30f,fbm(q*5.f-1,8,.55f)+.22f);
 float colour=sm(-.5f,.66f,fbm(q*5+5,4));
 V glow=V(.00075f,.00125f,.0026f);
 glow+=mix(V(.013,.029,.041),V(.022,.012,.034),colour)*(.4f+wide)*sq(outer);
 glow+=mix(V(.012,.026,.057),V(.058,.024,.021),colour)*((.25f+1.3f*knots)*belt+.27f*wide);
 glow+=V(.115,.087,.058)*(core*(.56f+.85f*knots));

 // T tracks transmission and L the accumulated foreground glow. Outside the belt we
 // skip this pass. Inside, sample seven positions along the direction.
 float T=1;
 V L=0;
 if(wide>.091f) for(int i=0;i<7;i++){
  V s=q*(1-i*.060f)+V(0,0,i*.003f);
  float thickness=expf(-abs(h-.081f*noise(s*8.f+17))*11.f);
  float t=fbm(s*12.7f+1.f,8,.57f);
  float tendrils=fbm(s*51.5f,6,.63f);

  // Convert the synthetic density to optical depth τ = 3.2 × dens. Beer–Lambert
  // attenuation gives transmission exp(−τ), hence opacity 1 − exp(−τ).
  float dens=sq(sat(.47f+t*.68f+tendrils*.19f))*thickness;
  float opacity=1-expf(-dens*3.2f);
  V emission=mix(V(.005,.054,.084),V(.112,.034,.02),sm(-.46f,.66f,noise(s*6.6f+9.f)));
  float edge=sq(sat(.69f-.85f*t+.14f*tendrils));

  // Accumulate emission from each layer through all preceding layers. At the end,
  // transmit the remaining background and estimate how many stars to place.
  L+=emission*(opacity*T*(.047f+edge)*(.3f+2.25f*core+.75f*outer));
  T*=1-opacity;
 }
 glow=glow*T+L+V(.00035,.00068,.00158);
 return {glow,(.13f+(wide+1.5f*belt+core*3)*T)*(.7f+.6f*knots)};
}

// Precompute the environment in longitude and latitude. Ray tracing later determines
// which sky direction each camera pixel actually sees.
void makeSky(){
 vector<V> img(SW*SH);vector<float> count(SW*SH);
 #pragma omp parallel for schedule(dynamic)
 for(int y=0;y<SH;y++)for(int x=0;x<SW;x++){
  V n=lnglat((x/(float)SW-.5f)*TAU,(.5f-y/(float)SH)*PI);
  Cloud a=nebula(n);
  img[y*SW+x]=a.light;
  count[y*SW+x]=a.stars;
 }

 // A fixed seed makes star placement reproducible. Sampling latitude via arcsin
 // compensates for the changing solid angle of a panorama pixel.
 Rng rng{507987};
 for(int i=0;i<2900000;i++){
  float x=SW*rng.r(),latitude=asinf(2*rng.r()-1),y=SH*(.5f-latitude/PI);
  float dens=count[min(SH-1,int(y))*SW+int(x)];
  if(rng.r()*4.6f>dens+.081f)continue;

  // Assign brightness and tint, then spread each star over neighboring pixels. Bright
  // stars get a stylized lens flare. Longitude wraps at the seam.
  float b=rng.r(); float lum=.018f/(.0026f+powf(b,1.36f));
  float temp=rng.r(); V col=mix(V(.4,.62,1),V(1,.944,.85),sm(0,.61f,temp));
  col=mix(col,V(1,.46,.25),sm(.67f,1,temp));
  if(i<2200000) lum*=.26f;
  bool giant=lum>2.8f;
  float sy=.48f+.18f*sqrtf(lum),sx=sy/max(.14f,cosf(latitude));
  int dy=giant?22:int(sy*4+1),dx=giant?34:min(24,int(sx*4+1));
  for(int j=max(0,int(y)-dy);j<=min(SH-1,int(y)+dy);j++)
   for(int k=int(x)-dx;k<=int(x)+dx;k++){
    float u=(k-x)/sx,v=(j-y)/sy,d=u*u+v*v;
    float g=expf(-.5f*d)+.043f*expf(-d*.104f);
    if(giant)g+=.052f/(1+.08f*d)+.083f*(expf(-.004f*u*u-2.5f*v*v)+expf(-.018f*v*v-2.7f*u*u));
    img[j*SW+(k&(SW-1))]+=col*(g*lum);
   }
 }
 dump("stars.raw",img);
}

int main(){makeSky();return 0;}
