// Minimal stand-in for the WND-CHARM image class that Ganalyzer (Shamir 2011, ASCL 1105.011) was written against.
// Only what Ganalyzer calls. Formulas follow wnd-charm/src/cmatrix.cpp: grey = .2989R+.5870G+.1140B, 1024-level Otsu, box Downsample, 1-based centroids.
#pragma once
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <cstdio>
#include <vector>
#include <new>
typedef unsigned char byte;
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
struct RGBcolor{byte red,green,blue;}; union color{RGBcolor RGB;}; struct pix_data{color clr; double intensity;}; typedef pix_data PIX_DATA;
class ImageMatrix{ public:
  int width,height,depth; unsigned short bits; std::vector<double> v;
  ImageMatrix():width(0),height(0),depth(1),bits(8){}
  ImageMatrix(int w,int h,int d):width(w),height(h),depth(1),bits(8),v((size_t)w*h,0.0){}
  ImageMatrix(ImageMatrix*m,int x1,int y1,int x2,int y2,int,int):width(x2-x1+1),height(y2-y1+1),depth(1),bits(m->bits),v((size_t)(x2-x1+1)*(y2-y1+1)){ for(int y=0;y<height;y++) for(int x=0;x<width;x++) v[(size_t)y*width+x]=m->v[(size_t)(y+y1)*m->width+x+x1]; }
  pix_data pixel(int x,int y,int){ pix_data p; p.clr.RGB.red=p.clr.RGB.green=p.clr.RGB.blue=0; p.intensity=(x<0||y<0||x>=width||y>=height)?0.0:v[(size_t)y*width+x]; return p; }
  void set(int x,int y,int,pix_data p){ if(x>=0&&y>=0&&x<width&&y<height) v[(size_t)y*width+x]=p.intensity; }
  ImageMatrix*duplicate(){return new ImageMatrix(*this);} int SaveTiff(char*){return 1;} int OpenImage(char*,int,void*,int,int,int,int){return 0;}
  void EdgeStatistics(long*,double*,double*,double*,double*,double*,double*,double*,double*,double*,double*,int){}
  double Otsu(){ const int L=1024; static thread_local double h[L],o[L],u[L]; for(int i=0;i<L;i++) h[i]=0; double mx=pow(2.0,bits)-1,n=(double)v.size(); for(double a:v){ long b=(long)(a*L/mx); if(b<0)b=0; if(b>=L)b=L-1; h[b]+=1; }
    o[0]=h[0]/n;u[0]=0; for(int i=1;i<L;i++){o[i]=o[i-1]+h[i]/n;u[i]=u[i-1]+i*h[i]/n;} int t=0; double ms=0; for(int i=0;i<L-1;i++){ double s=(o[i]!=0&&o[i]!=1)?pow(u[L-1]*o[i]-u[i],2)/(o[i]*(1-o[i])):0; if(s>ms){ms=s;t=i;} } return t/(double)(L-1)*mx; }
  void OtsuBinaryMaskTransform(){ double t=Otsu(); for(double&a:v) a=a>t?1:0; }
  long BWlabel(int){ std::vector<int> lab(v.size(),0); std::vector<size_t> st; int n=0; for(int x=0;x<width;x++) for(int y=0;y<height;y++){ size_t i=(size_t)y*width+x; if(v[i]==0||lab[i])continue; lab[i]=++n; st.push_back(i);   // 4-connected, same numbering order (column by column) as bwlabel
      while(!st.empty()){ size_t j=st.back(); st.pop_back(); int a=(int)(j%width),b=(int)(j/width); const int dx[4]={1,-1,0,0},dy[4]={0,0,1,-1}; for(int k=0;k<4;k++){ int c=a+dx[k],d=b+dy[k]; if(c<0||d<0||c>=width||d>=height)continue; size_t m=(size_t)d*width+c; if(v[m]!=0&&!lab[m]){lab[m]=n;st.push_back(m);} } } }
    for(size_t i=0;i<v.size();i++) v[i]=lab[i]; return n; }
  static std::vector<double> ds(const std::vector<double>&s,int w,int h,int nw,double dx){ std::vector<double> o((size_t)nw*h,0.0); for(int y=0;y<h;y++){ double x=0; int q=0; while(x<w){ double sum=0; int a=(int)floor(x); double f=ceil(x)-x; if(f>0&&a<w) sum+=s[(size_t)y*w+a]*f; for(a=(int)ceil(x);a<floor(x+dx);a++) if(a<w) sum+=s[(size_t)y*w+a]; f=x+dx-floor(x+dx); if(f>0&&a<w) sum+=s[(size_t)y*w+a]*f; if(q<nw) o[(size_t)y*nw+q]=sum/dx; x+=dx; q++; } } return o; }
  static std::vector<double> tr(const std::vector<double>&s,int w,int h){ std::vector<double> o(s.size()); for(int y=0;y<h;y++) for(int x=0;x<w;x++) o[(size_t)x*h+y]=s[(size_t)y*w+x]; return o; }
  void Downsample(double rx,double ry){ if(rx>1)rx=1; if(ry>1)ry=1; if(rx==1&&ry==1)return; int nw=(int)(rx*width),nh=(int)(ry*height); auto a=ds(v,width,height,nw,1/rx); a=tr(a,nw,height); a=ds(a,height,nw,nh,1/ry); v=tr(a,nh,nw); width=nw; height=nh; }
};
static long FeatureCentroid(ImageMatrix*m,double k,double*cx,double*cy,double*){ double sx=0,sy=0; long n=0; for(int y=0;y<m->height;y++) for(int x=0;x<m->width;x++) if(m->v[(size_t)y*m->width+x]==k){sx+=x+1;sy+=y+1;n++;} *cx=sx/n;*cy=sy/n; return n; }
