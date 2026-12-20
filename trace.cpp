// Find three emission events from a single moving cloud at one camera
// event. Only the numerical geodesic and the particle record are inputs.
// The continuous detector coordinate (x,y) has pixel center (i+0.5,j+0.5).
#include "clouds.h"
#include "beams.h"
using namespace gr;
using namespace clouds;
using Point=array<double,3>;
Camera observer;
Particle target;
double extra;
Point residual(Point p,int refine){
 Path ray;
 State v=observer.ray(ray,p[0],p[1]);
 // Same longitudinal step criterion as the renderer, fractionally
 // trimmed at the trial emission time. refine>1 is a convergence test.
 double left=p[2];
 for(int i=0;i<rays::MAXN && left>0;i++){
  double dt=min(left,rays::STEP);
  int steps=refine*(v.u>.37 || (v.u>.24&&abs(v.du)>.21)?2:1);
  for(int j=0;j<steps;j++)ray.step(v,dt/steps);
  left-=dt;
  if(v.u>1/RP || v.u<0)return {9,9,9};
 }
 double time=observer.clock-v.delay-star(target.r);
 double phi=observer.az+atan2(v.y,v.x)+v.drag-twist(target.r);
 extra=v.delay;
 return {v.u*target.r-1,v.z-target.mu,remainder(phi-target.phi-target.omega*time,2*PI_D)};
}
double norm(Point q){return sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]);}
Point shoot(Point p,int ref){
 for(int iter=0;iter<45;iter++){
  auto e=residual(p,ref);
  if(norm(e)<2.e-10)return p;
  double M[3][4];
  for(int j=0;j<3;j++){
   auto x=p,y=p;
   double delta=j==2?1.e-6:1.e-4;
   x[j]+=delta;y[j]-=delta;
   auto r=residual(x,ref),s=residual(y,ref);
   for(int i=0;i<3;i++)M[i][j]=(r[i]-s[i])/(2*delta);
   M[j][3]=-e[j];
  }
  for(int j=0;j<3;j++){
   for(int i=j+1;i<3;i++)if(abs(M[i][j])>abs(M[j][j]))swap(M[i],M[j]);
   double d=M[j][j];if(abs(d)<1.e-14)abort();
   for(int k=j;k<=3;k++)M[j][k]/=d;
   for(int i=0;i<3;i++)if(i!=j){
    double t=M[i][j];
    for(int k=j;k<=3;k++)M[i][k]-=t*M[j][k];
   }
  }
  double scale=1;bool ok=false;
  for(int it=0;it<25;it++){
   auto q=p;
   for(int i=0;i<3;i++)q[i]+=scale*M[i][3];
   if(norm(residual(q,ref))<norm(e)){p=q;ok=true;break;}
   scale*=.5;
  }
  if(!ok){fprintf(stderr,"Shooting stalled at %.6f %.6f %.6f error %.7g\n",p[0],p[1],p[2],norm(e));abort();}
 }
 abort();
}
int main(int argc,char **argv){
 W=1920;H=1080;pixel=1.f/540;
 observer.set(60.5/30);
 // Default is a source with nonzero contribution in all three sight
 // lines. "control" reproduces an initially selected, highly obscured one.
 bool control=argc>1&&string(argv[1])=="control";
 unsigned id=control?2872860:2871342;
 FILE *f=fopen("particles.bin","rb");assert(f);
 fseeko(f,id*sizeof(Particle),SEEK_SET);
 size_t got=fread(&target,sizeof target,1,f);fclose(f);assert(got==1&&target.id==id);
 // Initial estimates from a coarse detector search through this radial
 // cohort. The continuous shooting solver refines them without raster data.
 Point seeds[]={{785.75849,359.31993,3.12832126},{1142.58733,857.92199,3.53798071},{860.07833,621.81133,9.41177628}};
 if(control){
  seeds[0]={541.5,567.5,1.485};
  seeds[1]={1284.5,621.5,4.685};
  seeds[2]={866.5,671.5,8.424};
 }
 auto &c=observer;
 printf("id,r,mu,phi0,omega,R,latitude,phi_cam,t_cam,cx,cy,F,roll,pixel\n");
 printf("%d,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g\n",
 id,target.r,target.mu,target.phi,target.omega,c.R,c.el,c.az-twist(c.R),c.clock-star(c.R),c.cx,c.cy,c.F,c.bank,pixel);
 printf("path,refine,x,y,s,lambda,delay_M,earlier_s,residual\n");
 for(int n:{1,8}){
  double ref=0;
  for(int i=0;i<3;i++){
   auto t=shoot(seeds[i],n);
   double err=norm(residual(t,n)),D=extra+star(target.r)-star(c.R);
   if(i==0)ref=D;
   Path b;c.ray(b,t[0],t[1]);
   printf("%c,%d,%.10f,%.10f,%.12f,%.14f,%.12f,%.9f,%.3g\n",
     'A'+i,n,t[0],t[1],t[2],t[2]/b.scale,D,(D-ref)*UNIT,err);
   seeds[i]=t;
  }
 }
}
