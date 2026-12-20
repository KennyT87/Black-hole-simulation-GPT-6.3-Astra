#include "medium.h"
#include "film.h"
using namespace transfer;

namespace {
Camera cam;
constexpr int TILE=8;
float blur;
long long traced=0,aa=0;
struct Block {
 Trace list[TILE+1][TILE+1];
 bool ready[TILE+1][TILE+1];
 int x0,y0;
 long long raysDone=0,fine=0;
 Trace &fetch(int i,int j){
  Trace &t=list[i][j];
  if(!ready[i][j]){
   ready[i][j]=true;raysDone++;
   t.run(cam,x0+i,y0+j);
  }
  return t;
 }
 inline V stars(V d,float lod){
  return skyColor(unit(d),lod)*V(.23f,.33f,.51f)*SOURCE_SCALE;
 }
 V single(const Trace &p,float lod){
  Pixel r={0,1,p.E,p.L,p.inv};
  for(int m=0;m<p.n;m++){
   auto &v=p.node[m];
   if(abs(v.pos.z)>.195f||v.pos.u>.59f)continue;
   apply(r,segment(p,m),blur);
  }
  if(p.escapes)r.L+=stars(p.sky,lod)*r.T;
  return r.L;
 }
 void tile(int i,int j,int n){
  int X=x0+i,Y=y0+j;
  Trace &a=fetch(i,j),&b=fetch(i+n,j),&c=fetch(i,j+n),&d=fetch(i+n,j+n);
  int lo=min({a.n,b.n,c.n,d.n}),hi=max({a.n,b.n,c.n,d.n});
  int exit=a.escapes+b.escapes+c.escapes+d.escapes;
  float diff=max(max(len(a.sky-b.sky),len(c.sky-d.sky)),max(len(a.sky-c.sky),len(b.sky-d.sky)));
  // Departure of neighboring rays in the sky and accumulated Mino
  // span estimate differential magnification. Split at the shadow edge,
  // the photon ring and its higher-order images.
  bool edge=exit%4||hi-lo>3||diff>.22f||(hi>=MAXN&&lo<MAXN);
  if(n>1&&(edge||hi-lo>2||diff>.143f||(hi>112&&n>3))){
   int m=n/2;
   tile(i,j,m);tile(i+m,j,m);tile(i,j+m,m);tile(i+m,j+m,m);
   return;
  }
  float lod=log2f(max(.0001f,diff*(8192/TAU)*.88f/n));
  if(n==1&&edge){
   // Four genuine geodesics integrated separately for a pixel whose
   // corners cannot safely share one interpolated trajectory.
   frame[Y*W+X]=(single(a,lod)+single(b,lod)+single(c,lod)+single(d,lod))*(.25f*cam.exposure);
   fine++;return;
  }
  int scale=(n<=2&&(diff>.112f||hi-lo>1||hi>105))?2:1;
  int N=n*scale;
  fine+=scale>1?n*n:0;
  float h=1.f/N;
  Pixel p[TILE*TILE];
  for(int y=0;y<N;y++){
   float dy=h*(y+.5f);
   for(int x=0;x<N;x++){
    float dx=h*(x+.5f);
    auto blend=[&](auto field){return mix(mix(a.*field,b.*field,dx),mix(c.*field,d.*field,dx),dy);};
    p[y*N+x]={0,1,blend(&Trace::E),blend(&Trace::L),blend(&Trace::inv)};
   }
  }
  for(int m=0;m<lo;m++){
   P A=a.node[m].pos,B=b.node[m].pos,C=c.node[m].pos,D=d.node[m].pos;
   if(min({A.z,B.z,C.z,D.z})>.19f||max({A.z,B.z,C.z,D.z})<-.19f||
       min({A.u,B.u,C.u,D.u})>.58f)continue;
   Segment s=segment(a,m),t=segment(b,m),u=segment(c,m),v=segment(d,m);
   Segment l=sub(u,s),r=sub(v,t);
   for(int y=0;y<N;y++){
    Segment w=slide(s,l,(y+.5f)*h),z=slide(t,r,(y+.5f)*h),dx=sub(z,w);
    if(min({w.p.z,z.p.z,w.q.z,z.q.z})>.100f||max({w.p.z,z.p.z,w.q.z,z.q.z})<-.100f)continue;
    for(int x=0;x<N;x++)apply(p[y*N+x],slide(w,dx,(x+.5f)*h),blur);
   }
  }
  for(int y=0;y<n;y++)for(int x=0;x<n;x++){
   V L=0;
   for(int yy=y*scale;yy<(y+1)*scale;yy++)for(int xx=x*scale;xx<(x+1)*scale;xx++){
    Pixel &v=p[yy*N+xx];
    L+=v.L;
    if(exit==4&&v.T>.001f){
     float dx=h*(xx+.5f),dy=h*(yy+.5f);
     V dir=mix(mix(a.sky,b.sky,dx),mix(c.sky,d.sky,dx),dy);
     L+=stars(dir,lod)*v.T;
    }
   }
   frame[(Y+y)*W+X+x]=L*(cam.exposure/(scale*scale));
  }
 }
};
void renderFrame(int f){
 double s=(f+.5)/FPS;
 cam.set(s);
 // Keep detector highlights below the shoulder as the bright face turns.
 cam.exposure*=(.88f+.055f*sm(42,49,s)-.095f*sm(17,26,s)*sm(40,34,s))/SOURCE_SCALE;
 traced=aa=0;
 // Opening and closing are editorial. Stop the integration while the
 // falling geodesic is still regular. Leave a short audio tail.
 if(s<67.73){
  blur=.52f*mix(5.65f,.7f,sm(50,60,s))/(FPS*sqrtf(12.f));
  #pragma omp parallel
  {
   auto *b=new Block;
   #pragma omp for schedule(dynamic,1)
   for(int id=0;id<(W/TILE)*(H/TILE);id++){
    b->y0=id/(W/TILE)*TILE;b->x0=id%(W/TILE)*TILE;
    memset(b->ready,0,sizeof b->ready);
    b->tile(0,0,TILE);
   }
   #pragma omp atomic
   traced+=b->raysDone;
   #pragma omp atomic
   aa+=b->fine;
   delete b;
  }
 }else fill(frame.begin(),frame.end(),V(0));
 // Narrow optical low-pass on the linear image. Its five taps
 // temper one-pixel glints before the nonlinear highlight rolloff.
 static vector<V> detector;
 detector.resize(W*H);
 #pragma omp parallel for
 for(int y=0;y<H;y++)for(int x=0;x<W;x++){
  int i=y*W+x;
  if(x==0||x+1==W||y==0||y+1==H){detector[i]=frame[i];continue;}
  detector[i]=frame[i]*.72f+(frame[i-1]+frame[i+1]+frame[i-W]+frame[i+W])*.07f;
 }
 frame.swap(detector);
 film::develop(f,sm(-.12f,1.20f,s)*sm(67.73f,67.57f,s));
}
}
int main(int argc,char **argv){
 if(argc<3){fprintf(stderr,"render first last [height] [pipe|stride]\n");return 1;}
 int first=atoi(argv[1]),last=atoi(argv[2]);
 bool pipe=argc>4&&string(argv[4])=="pipe";
 H=argc>3?atoi(argv[3]):1080;W=16*H/9;pixel=2.f/H;
 int stride=pipe||argc<5?1:atoi(argv[4]);
 if(H%72||H<144||first<0||last>=TOTAL||stride<1||last<first)return 1;
 clouds::load();frame.resize(W*H);
 sky.load("stars.raw",8192,4096,11);
 double start=omp_get_wtime();
 for(int f=first;f<=last;f+=stride){
  double a=omp_get_wtime();
  renderFrame(f);
  FILE *fp=stdout;
  if(!pipe){
   char name[64];sprintf(name,"check%04d.ppm",f);
   fp=fopen(name,"wb");if(!fp)return 1;
   fprintf(fp,"P6\n%d %d\n255\n",W,H);
  }
  if(fwrite(film::rgb.data(),1,3*W*H,fp)!=size_t(3*W*H))return 2;
  if(!pipe)fclose(fp);
  if(!pipe||f%10==0||f==last)fprintf(stderr,"Frame %04d R %.5f  %lld rays  %lld AA pixels  %.4fs  elapsed %.1fs\n",
    f,cam.R,traced,aa,omp_get_wtime()-a,omp_get_wtime()-start);
 }
}
