"""Follow-up images. 'calib': learn the paper's colour stretch from its printed panels (never uses directions). Later steps import load(), rgb8(), crop()."""
import numpy as np, pandas as pd, json
from scipy.ndimage import zoom
from common import *
GB=os.environ.get('GAN_BULK',os.path.abspath(os.path.join(BULK,'..','ganalyzer'))); NX,NY=25000,27700
def load(): return [np.memmap(os.path.join(GB,'jades',b+'.f16'),np.float16,'r',shape=(NY,NX)) for b in ('f444w','f200w','f090w')]      # red, green, blue; MJy/sr x 100
def xy(ra,dec):
    from astropy.wcs import WCS; from astropy.io import fits
    f=os.path.join(GB,'jades','head.txt'); w=WCS(fits.Header.fromtextfile(f)); return w.all_world2pix(ra,dec,0)
def crop(M,x,y,h):
    """square cut of half-size h around pixel (x,y), returned North up, East left"""
    x,y=int(round(x)),int(round(y)); o=np.zeros((3,2*h+1,2*h+1),np.float32); a,b,c,d=max(y-h,0),min(y+h+1,NY),max(x-h,0),min(x+h+1,NX)
    if b<=a or d<=c: return o[:,::-1].transpose(1,2,0)
    for k in range(3): o[k,a-y+h:b-y+h,c-x+h:d-x+h]=M[k][a:b,c:d]
    return o[:,::-1].transpose(1,2,0)
def stretch(f,p):
    """each channel separately: asinh between a black point and a white point, as measured from the paper's printed panels. p = 3 x (black, ln softening, ln white/softening)"""
    return np.stack([255*np.clip(np.arcsinh(np.clip((f[...,k]-q[0])/np.exp(q[1]),0,None))/np.arcsinh(np.exp(q[2])),0,1) for k,q in enumerate(p)],-1)
def panel(im,n):
    k,s=(im[0].shape[1]//127,127); i=n-1 if n<106 else n-106; im=im[0] if n<106 else im[1]; k=im.shape[1]//127; return im[i//k*s:i//k*s+s,i%k*s:i%k*s+s].astype(np.float32)
if __name__=='__main__' and sys.argv[1]=='calib':
    from PIL import Image; from scipy.optimize import least_squares; from scipy.signal import fftconvolve; from concurrent.futures import ThreadPoolExecutor
    S=os.path.abspath(os.path.join(BULK,'..','paper2025','src')); im=[np.asarray(Image.open(os.path.join(S,f)).convert('RGB')) for f in ('ccw.jpg','cw.jpg')]; t=pd.read_csv(os.path.join(GB,'paper_tables.csv')); t=t[t.n<264]; x,y=xy(t.ra.values,t.dec.values); M=load(); L=np.array([.2989,.587,.114]); Q=np.linspace(2,99.7,60)
    p=[[.18,np.log(.47),np.log(940)],[.12,np.log(.56),np.log(2240)],[.03,np.log(.71),np.log(190)]]      # first guess from earlier rounds
    def ncc(big,tpl):
        k=tpl-tpl.mean(); o=np.ones_like(tpl); n=tpl.size; c=fftconvolve(big,k[::-1,::-1],'valid'); s=fftconvolve(big,o,'valid'); v=fftconvolve(big**2,o,'valid')-s*s/n; r=c/np.sqrt(np.maximum(v,n*4)*(k**2).sum()); j=np.unravel_index(np.argmax(r),r.shape); return r[j],j
    def one(w):
        n,a,b=w; P=panel(im,n); tpl=P[2:92,2:125]@L; best=(-1,0,(0,0)); C=crop(M,a,b,200)
        for h in np.unique(np.geomspace(18,145,26).astype(int)):
            H=int(h*1.35)+2; c=C[200-H:201+H,200-H:201+H]; z=zoom((stretch(c,p)@L).astype(np.float32),127/(2*h+1),order=1)
            if min(z.shape)<132: continue
            r,j=ncc(z,tpl)
            if r>best[0]: best=(r,h,j)
        r,h,j=best; H=int(h*1.35)+2; c=C[200-H:201+H,200-H:201+H]; z=np.stack([zoom(c[...,k],127/(2*h+1),order=1) for k in range(3)],-1); return n,r,h,z[j[0]:j[0]+90,j[1]:j[1]+123],P[2:92,2:125]
    for it in range(3):
        with ThreadPoolExecutor(8) as ex: W=list(ex.map(one,list(zip(t.n,x,y))[it%3::3]))
        U=[w for w in W if w[1]>.93]; new=[]; print('round',it+1,'panels matched r>0.93:',len(U),'of',len(W),'median r %.3f'%np.median([w[1] for w in W]),'panel half-size px',np.percentile([w[2] for w in U],[5,50,95]))
        for k in range(3):
            X=np.array([np.percentile(w[3][...,k],Q) for w in U]); Y=np.array([np.percentile(w[4][...,k],Q) for w in U]); f=lambda q:((stretch(X[...,None],[q])[...,0]-Y)/8).ravel(); r=min((least_squares(f,[b0,np.log(s),np.log(u)],loss='soft_l1',max_nfev=200) for b0 in (-1,0,1) for s in (1,5,30) for u in (20,200)),key=lambda r:r.cost); e=stretch(X[...,None],[r.x])[...,0]-Y; new.append(list(r.x)); print('  ','RGB'[k],'black %.2f soft %.2f white %.0f'%(r.x[0],np.exp(r.x[1]),np.exp(r.x[1]+r.x[2])),'median |error| %.1f'%np.median(abs(e)),'panel-to-panel scatter %.1f of 255'%np.std(np.median(e,1)))
        p=new
    json.dump(p,open(R('followup_stretch.json'),'w')); cc=[np.corrcoef((stretch(w[3],p)@L).ravel(),(w[4]@L).ravel())[0,1] for w in U]; print('grey picture, mine against the paper: median correlation %.3f'%np.median(cc))
    o=np.zeros((2*182,8*126,3),np.uint8)
    for i,w in enumerate(sorted(W,key=lambda w:w[0])[::max(1,len(W)//16)][:16]): r,c=divmod(i,8); o[r*182:r*182+90,c*126:c*126+123]=w[4]; o[r*182+91:r*182+181,c*126:c*126+123]=stretch(w[3],p)
    Image.fromarray(o).save(os.path.join(GB,'look.png'))
