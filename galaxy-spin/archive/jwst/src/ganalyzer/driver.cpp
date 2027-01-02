// Calls the ORIGINAL Ganalyzer functions (ganalyzer_orig.inc is cut, unedited, from the archived ganalyzer.cpp by build.py) on one object and reports the arms it finds.
#include "shim.h"
// Ganalyzer leaks its radial arrays; give new[] a block that is rewound after every galaxy
static thread_local char*blk=nullptr; static thread_local size_t used=0; static const size_t CAP=(size_t)96<<20;
void*operator new[](size_t n){ if(!blk){blk=(char*)malloc(CAP);} n=(n+31)&~(size_t)31; if(used+n>CAP) throw std::bad_alloc(); void*p=blk+used; used+=n; return p; }
void operator delete[](void*)noexcept{} void operator delete[](void*,size_t)noexcept{}
void operator delete(void*p)noexcept{ if(blk&&(char*)p>=blk&&(char*)p<blk+CAP) return; free(p); } void operator delete(void*p,size_t)noexcept{ operator delete(p); } void*operator new(size_t n){ void*p=malloc(n?n:1); if(!p) throw std::bad_alloc(); return p; }
#define min(a,b) (((a)<(b))?(a):(b))
#define max(a,b) (((a)>(b))?(a):(b))
#define printf(...) ((void)0)
#define left left_g
#define right right_g
#include "ganalyzer_orig.inc"
#undef printf
struct Out{ int found,pixels,spiral,zone,narms,npeaks,sizeL,size2; double radius,round,slopeL,seL,slope2,se2,cx,cy; int plus,minus,isobj; double pooled; };
// g: grey image (0-255), w x h; lab: 0/1 mask or NULL (then Otsu on this image). The object nearest the image centre is analysed. minpix: smallest object.
extern "C" __declspec(dllexport) int analyse(const float*g,const unsigned char*mask,int w,int h,int minpix,int single,Out*o){
  used=0; memset(o,0,sizeof(Out)); ImageMatrix M(w,h,1); for(size_t i=0;i<M.v.size();i++) M.v[i]=g[i]; ImageMatrix L=M; if(mask){ for(size_t i=0;i<L.v.size();i++) L.v[i]=mask[i]; } else L.OtsuBinaryMaskTransform(); int n=L.BWlabel(4);
  int k=0; double best=1e9; for(int y=0;y<h;y++) for(int x=0;x<w;x++){ double q=L.v[(size_t)y*w+x]; if(q==0)continue; double d=hypot(x-(w-1)/2.0,y-(h-1)/2.0); if(d<best){best=d;k=(int)q;} } if(!k||best>6) return 0;
  int px=0; for(double q:L.v) px+=(q==k); o->pixels=px; if(px<=minpix) return 0; long cx,cy; double mx,my; FindCenter(&M,&L,k,&cx,&cy,&mx,&my); double R=FindRadius(&L,k,cx,cy),rot; o->radius=R; o->round=elpticallity(&L,k,cx,cy,&rot); o->cx=cx;o->cy=cy; if(o->round<0.20){o->found=2; return 1;}
  ImageMatrix*D=&M,*DL=&L; if(R>=100){ int x1=max(cx-1.1*R,0),y1=max(cy-1.1*R,0),x2=min(cx+1.1*R,w-1),y2=min(cy+1.1*R,h-1); D=new ImageMatrix(&M,x1,y1,x2,y2,0,0); D->Downsample(100/R,100/R); DL=new ImageMatrix(&L,x1,y1,x2,y2,0,0); DL->Downsample(100/R,100/R); FindCenter(D,DL,k,&cx,&cy,&mx,&my); R=FindRadius(DL,k,cx,cy); }
  if(R<8){ if(D!=&M){delete D;delete DL;} return 0; }
  o->isobj=isobject(&M,&L,k,cx,cy);
  const double z[5][2]={{.4,.75},{.3,.65},{.2,.55},{.1,.45},{.5,.85}}; double*val[360]; long lg=0,sl=0;      // the five rings of ClassifyGalaxy, same order, stop at the first that looks spiral
  if(single){ long rc=GetRadials(D,DL,k,cx,cy,R,.1,1.0,0,NULL,val); long na=FindPeaks(val,rc,NULL,arms); double sxx=0,sxy=0; int b=-1; for(int a=0;a<na;a++){ double n=arms[a].size,q=n*(n*n-1)/12; sxx+=q; sxy+=q*arms[a].slope; o->npeaks+=arms[a].size; if(arms[a].slope>0)o->plus+=arms[a].size; else o->minus+=arms[a].size; if(b<0||arms[a].size>arms[b].size)b=a; } o->narms=na; if(na){ o->pooled=sxy/sxx; o->slopeL=arms[b].slope; o->seL=arms[b].standard_error; o->sizeL=arms[b].size; } o->found=1; if(D!=&M){delete D;delete DL;} return 1; }      // 2025 version: one ring, 0.1 to 1.0 of .95 R
  for(int i=0;i<5;i++){ long rc=GetRadials(D,DL,k,cx,cy,R,z[i][0],z[i][1],0,NULL,val); long na=FindPeaks(val,rc,NULL,arms); lg=sl=0; int s=IsSpiral(arms,na,lg,sl); if(i==4&&na==1&&fabs(arms[0].slope)<0.7) s=0; if(s||i==0){ o->zone=i;o->narms=na;o->npeaks=0;o->plus=o->minus=0; for(int a=0;a<na;a++){o->npeaks+=arms[a].size; if(arms[a].slope>0)o->plus+=arms[a].size; else o->minus+=arms[a].size;} if(na==1)lg=0; if(na>=1){o->slopeL=arms[lg].slope;o->seL=arms[lg].standard_error;o->sizeL=arms[lg].size;} if(na>=2){o->slope2=arms[sl].slope;o->se2=arms[sl].standard_error;o->size2=arms[sl].size;} } if(s){o->spiral=1;break;} }
  o->found=1; if(D!=&M){delete D;delete DL;} return 1; }
// peak map of one ring (from..to, fractions of .95 R), 35 x 360, straight from the original GetRadials + Search1HighRes, for comparison with Figure 3 of the 2025 paper
extern "C" __declspec(dllexport) int peakmap(const float*g,int w,int h,double from,double to,unsigned char*pk,float*rad,double*R_){
  used=0; ImageMatrix M(w,h,1); for(size_t i=0;i<M.v.size();i++) M.v[i]=g[i]; ImageMatrix L=M; L.OtsuBinaryMaskTransform(); L.BWlabel(4); int k=0; double best=1e9; for(int y=0;y<h;y++) for(int x=0;x<w;x++){ double q=L.v[(size_t)y*w+x]; if(q==0)continue; double d=hypot(x-(w-1)/2.0,y-(h-1)/2.0); if(d<best){best=d;k=(int)q;} } if(!k) return 0;
  long cx,cy; double mx,my; FindCenter(&M,&L,k,&cx,&cy,&mx,&my); double R=FindRadius(&L,k,cx,cy); *R_=R; double*val[360]; long rc=GetRadials(&M,&L,k,cx,cy,R,from,to,0,NULL,val); memset(pk,0,35*360);
  for(int a=0;a<rc&&a<35;a++){ double mn=10E10,s[480],d[480]; for(int b=0;b<360;b++){ if(val[a][b]<mn&&val[a][b]>0) mn=val[a][b]; rad[a*360+b]=(float)val[a][b]; } for(int b=0;b<480;b++) s[b]=val[a][(b+300)%360]; int n=Search1HighRes(s,d,480,10,0.05,0,1,1,1); for(int b=0;b<n;b++) if(fPositionX[b]>=60&&fPositionX[b]<420&&val[a][fPositionX[b]-60]-mn>20) pk[a*360+fPositionX[b]-60]=1; }
  return (int)rc; }
