"""Follow-up test 4: original Ganalyzer functions on every object of the JADES GOODS-S colour mosaic, real and mirrored. Objects = connected pixels above one field-wide Otsu threshold, as the software does."""
import importlib, json, numpy as np, pandas as pd
from scipy import ndimage as nd, stats; from scipy.spatial import cKDTree
from gan import *; from common import *
I=importlib.import_module('14_gan_images'); G5=importlib.import_module('15_gan_tests'); STR=G5.STR; T=json.load(open(os.path.join(I.GB,'field_otsu.json')))['T']; CORE,MAR=2500,450; M=I.load(); V='' if not os.environ.get('GAN_VARIANT') else '_'+os.environ['GAN_VARIANT']
def tile(t):
    y0,x0=t; a,b,c,e=max(y0-MAR,0),min(y0+CORE+MAR,I.NY),max(x0-MAR,0),min(x0+CORE+MAR,I.NX); f=np.stack([m[a:b,c:e].astype(np.float32) for m in M],-1); ok=(f!=0).all(-1)
    if ok[::10,::10].mean()<.002: return []
    f[~ok]=0; g=grey(I.stretch(f,STR).clip(0,255)); lab,n=nd.label(g>T); out=[]
    if not n: return []
    size=np.bincount(lab.ravel(),minlength=n+1)
    for k,s in enumerate(nd.find_objects(lab),1):
        if size[k]<=400 or s is None: continue
        m=lab[s]==k; yy,xx=np.nonzero(m); cy,cx=yy.mean()+s[0].start,xx.mean()+s[1].start
        if not (y0<=cy+a<y0+CORE and x0<=cx+c<x0+CORE): continue
        j=np.argmin((yy-yy.mean())**2+(xx-xx.mean())**2); py,px=yy[j]+s[0].start,xx[j]+s[1].start; h=int(max(py-s[0].start,s[0].stop-py,px-s[1].start,s[1].stop-px)*1.25)+6; cg=np.zeros((2*h+1,2*h+1),np.float32); cm=np.zeros((2*h+1,2*h+1),np.uint8); u,v,w,z=max(py-h,0),min(py+h+1,g.shape[0]),max(px-h,0),min(px+h+1,g.shape[1])
        cg[u-py+h:v-py+h,w-px+h:z-px+h]=g[u:v,w:z]; cm[u-py+h:v-py+h,w-px+h:z-px+h]=lab[u:v,w:z]==k; r=G5.views((cg[::-1],cm[::-1])); out.append([cx+c,cy+a,int(size[k]),r[0].radius,r[0].round]+[(rule_pooled if SINGLE else rule_code)(o) for o in r]+[(rule_3to1 if SINGLE else rule_paper)(o) for o in r])
    return out
if __name__=='__main__':
    ts=[(y,x) for y in range(0,I.NY,CORE) for x in range(0,I.NX,CORE)]; rows=[r for q in many(tile,ts,5) for r in q]; d=pd.DataFrame(rows,columns=['x','y','pix','rad','round']+[f'{n}{k}' for n in 'cp' for k in range(8)]); d.to_parquet(os.path.join(I.GB,f'mosaic{V}.parquet')); print('objects above threshold and over 400 pixels',len(d)); O=dict(objects=len(d)); rg=np.random.default_rng(3); sh=np.array([1]*4+[-1]*4)
    for n,nm in (('c','all arms together' if SINGLE else '2011 code'),('p','3 to 1' if SINGLE else '2025 wording')):
        A=d[[f'{n}{k}' for k in range(8)]].values; cnt=lambda v:(int((v>0).sum()),int((v<0).sum())); a,b=cnt(A[:,0]),cnt(A[:,4]); up=(A>0).sum(1); dn=(A<0).sum(1); k=rg.integers(0,len(A),(3000,len(A))); B=100*up[k].sum(1)/(up[k].sum(1)+dn[k].sum(1)); tot=100*up.sum()/(up.sum()+dn.sum())
        line=f'{nm}: real field {a[0]} CW / {a[1]} CCW = {100*a[0]/sum(a):.1f} ± {50/sum(a)**.5:.1f}% | mirrored field {b[0]} CW / {b[1]} CCW = {100*b[0]/sum(b):.1f}% | exact inverse for {np.mean(A[:,0]==-A[:,4])*100:.1f}% of objects ({int((A[:,0]!=-A[:,4]).sum())} differ) | averaged over all 8 views (sky cancels) {tot:.2f}% CW [{np.percentile(B,2.5):.2f}, {np.percentile(B,97.5):.2f}]'; print(line); O[nm]=dict(real=a,mirrored=b,inverse=float(np.mean(A[:,0]==-A[:,4])),code_share=tot,ci=np.percentile(B,[2.5,97.5]).tolist())
    json.dump(O,open(R(f'followup_mosaic{V}.json'),'w'),indent=1)
