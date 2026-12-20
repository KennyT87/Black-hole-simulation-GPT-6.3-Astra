// Composite RGBA layers on the uncompressed original. Small, staggered rises
// for the heading, interpretation and mathematics. Coordinates in film pixels.
#include "common.h"
#include <fstream>
using Byte=unsigned char;

// This optional pass starts with a finished RGB image. panels.py supplies the
// transparent caption artwork. The clean cut bypasses this program.
constexpr int width=1920,height=1080,w=660,h=382;
struct Cue{float a,b;int x,y;};
vector<Cue> cue;
vector<Byte> layer[4];
vector<Byte> pixels(3*width*height);

// Layer 0 is a full-frame vignette. Layers 1–3 contain the section, title and
// explanation, and equation. The latter use small transparent canvases.
void stamp(int k,int x,int y,float opacity,float lift){
 int a=k?w:width,b=k?h:height;

 // Split upward or downward animation into whole scanlines and a fractional
 // remainder. Blend into neighboring rows to keep the motion smooth.
 int off=int(floor(lift));float sub=lift-off;
 if(opacity<.0005f)return;
 #pragma omp parallel for num_threads(3) schedule(static)
 for(int row=0;row<b;row++){
  int dst=y+row+off;
  if(dst<0||dst>=height)continue;

  // p and q are neighboring rows of the source RGBA image. out points to the
  // destination RGB pixel. All supplied caption boxes fit inside the film.
  const Byte*p=layer[k].data()+4*a*row;
  const Byte*q=row?p-4*a:p;
  Byte*out=pixels.data()+3*(dst*width+x);
  for(int j=0;j<a;j++,p+=4,q+=4,out+=3){
   // Interpolate coverage and color together. The destination keeps the fraction
   // not covered by either of the source samples.
   float alpha=p[3]*(opacity*(1-sub)/255.f),beta=q[3]*(opacity*sub/255.f);
   if(alpha+beta<.001f)continue;
   for(int c=0;c<3;c++)
    out[c]=Byte((1-alpha-beta)*out[c]+alpha*p[c]+beta*q[c]+.5f);
  }
 }
}
int main(int argc,char **argv){
 // Read the ten start/end times and screen anchors. Only the current cue's four
 // layers need to be resident at once.
 ifstream list("ink/cues.txt");Cue c;
 while(list>>c.a>>c.b>>c.x>>c.y)cue.push_back(c);
 if(cue.size()!=10)return 1;
 int lo=argc>1?atoi(argv[1]):0,hi=argc>2?atoi(argv[2]):2039;
 FILE*in=fopen("picture.rgb","rb");if(!in)return 1;

 // The input has fixed-size frames, so random access is multiplication by frame
 // size. The optional lo and hi let us test just one caption.
 fseeko(in,lo*pixels.size(),SEEK_SET);
 int current=-1;
 for(int i=lo;i<=hi;i++){
  if(fread(pixels.data(),1,pixels.size(),in)!=pixels.size())return 2;
  float t=i/30.f;
  for(int k=0;k<int(cue.size());k++){
   Cue e=cue[k];
   if(t<e.a||t>=e.b)continue;
   if(k!=current){
    for(int j=0;j<4;j++){
     layer[j].resize(4*(j?w*h:width*height));
     string name="ink/"+to_string(k)+"-"+to_string(j)+".rgba";
     readRaw(name.c_str(),layer[j]);
    }
    current=k;
   }

   // A smooth fade darkens the sky behind the text. Text groups follow at 117 ms
   // intervals and travel only a few pixels.
   float t1=t-e.a,t2=e.b-t;
   stamp(0,0,0,sm(0,.53f,t1)*sm(0,.59f,t2),0);
   for(int j=1;j<=3;j++){
    float delay=(j-1)*.117f;
    float appear=sm(0,.50f,t1-delay),disappear=sm(.045f,.51f,t2-delay*.36f);
    float dy=14*sq(1-sm(0,.68f,t1-delay))-6*sq(1-disappear);
    stamp(j,e.x,e.y,appear*disappear,dy);
   }
  }

  // Forward a complete RGB frame, including on frames without captions. The shell
  // script feeds these bytes to the encoder.
  if(fwrite(pixels.data(),1,pixels.size(),stdout)!=pixels.size())return 3;
 }
}
