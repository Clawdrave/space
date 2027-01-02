"""Visual and numeric parity check against Hubble: arm-structured galaxies in every field, JWST next to Hubble (CDS sky maps, made independently of our mosaics).
Both panels of a galaxy are flipped together by a hidden coin toss: the sheet shows whether they match, not the true direction. 'armcorr' correlates the arm pattern after removing the smooth light."""
import sys, json, io, glob, requests, numpy as np, pandas as pd, concurrent.futures as cf
from astropy.io import fits; from PIL import Image, ImageDraw; from scipy.ndimage import gaussian_filter as G
from common import *
S=requests.Session(); S.headers['User-Agent']='generic-python-client'; HST=['CDS/P/HST/GOODS/i','CDS/P/COSMOS-Web/DR1/HST/ACS/F814W','CDS/P/HST/I','CDS/P/HST/wideV','CDS/P/HST/H','CDS/P/HST/SDSSz','CDS/P/HST/V']
def ext(r,d,fov,want):
    for h in HST:
        if ('GOODS' in h and not want.startswith('GOODS')) or ('COSMOS' in h and not want.startswith('COSMOS')): continue
        try: f=fits.open(io.BytesIO(S.get('https://alasky.cds.unistra.fr/hips-image-services/hips2fits',params=dict(hips=h,width=128,height=128,fov=fov/3600,projection='TAN',coordsys='icrs',ra=r,dec=d,format='fits'),timeout=12).content))[0]
        except Exception: continue
        x=np.asarray(f.data,float)
        if np.isfinite(x).mean()>.97 and np.nanstd(x)>0 and (x==0).mean()<.05:
            hd=f.header; c2=hd.get('CD2_2',hd.get('CDELT2')); c1=hd.get('CD1_1',hd.get('CDELT1')); x=np.nan_to_num(x,nan=np.nanmedian(x)); x=x[::-1] if c2>0 else x; x=x[:,::-1] if c1>0 else x; return h[6:],x   # North up, East left
    return None,None
def arms(a): a=a-np.median(np.r_[a[:8].ravel(),a[-8:].ravel()]); s=np.percentile(G(a,2)[48:80,48:80],95); a=np.clip(G(a,1.)/s,-.1,8); return ((a-G(a,7))/(G(a,7)+.1))[24:104,24:104]

def cc(a,b,fov,mx=.6):
    """best arm-pattern correlation allowing a shift up to mx arcsec (old Hubble astrometry is off by ~0.3"); the same freedom is given to every orientation"""
    k=min(int(round(mx/(fov/128))),14); a=arms(a)[14:-14,14:-14]; b=arms(b); n=a.shape[0]; a=(a-a.mean())/a.std(); best=(-1,0,0)
    for i in range(-k,k+1):
        for j in range(-k,k+1): w=b[14+i:14+i+n,14+j:14+j+n]; v=float((a*(w-w.mean())).mean()/(w.std()+1e-9)); best=max(best,(v,i,j))
    return best
C=pd.read_parquet(D('cat','all.parquet')); rg=np.random.default_rng(int.from_bytes(os.urandom(8),'little'))
PICK={'GOODS-S':'gds-grizli-v7.2','GOODS-S SW':'gds-sw-grizli-v7.0','GOODS-N':'gdn-grizli-v7.3','EGS':'ceers-full-grizli-v7.4','COSMOS E':'primer-cosmos-east-grizli-v7.0','COSMOS W':'primer-cosmos-west-grizli-v7.0','UDS N':'primer-uds-north-grizli-v7.2','UDS S':'primer-uds-south-grizli-v7.2','A2744':'abell2744clu-grizli-v7.2','NEP NEXUS':'nexus-nep-grizli-v7.4','NEP IDF':'spitzer_idf-grizli-v7.4'}
un=lambda u: (np.sinh(u.astype(np.float32)/255*(ca+cb)-ca)/8); ca,cb=np.arcsinh(2.4),np.arcsinh(64.)   # unpack only the galaxies needed
if sys.argv[1]!='sheet': PICK={k:v for k,v in list(PICK.items())[int(sys.argv[1])::3]}
if sys.argv[1]!='sheet':
    J=[]
    for f,k in PICK.items():
        z=np.load(D('cut',k+'-f200w.npz')); d=C.loc[z['idx']]; ok=(z['zf']<.01)&d.mag_auto.between(18.5,22).values&d.r50.between(.4,1.6).values&d.ba.between(.5,.92).values; I=np.where(ok)[0]; I=I[np.argsort(-d.r50.values[I])][:70]; im=un(z['u8'][I]); p=np.array([a[59:69,59:69].mean()/a[40:88,40:88].mean() for a in im]); st=np.array([arms(a.astype(float))[16:64,16:64].std() for a in im]); st[p>6]=0   # p: star-like
        for j in np.argsort(-st)[:7]: J.append((f,im[j].astype(float),d.iloc[I[j]]))
    def one(j):
        f,a,r=j; h,x=ext(r.ra,r.dec,9*np.clip(r.r50,.2,2),f); return f,a,x,h,9*np.clip(r.r50,.2,2)
    with cf.ThreadPoolExecutor(4) as P: Q=[q for q in P.map(one,J) if q[2] is not None]
    T={}; K=[]
    for f in PICK:
        q=[x for x in Q if x[0]==f]
        if not q: T[f]=None; print(f'{f:11s} no Hubble image'); continue
        c=np.array([[cc(a,x,fv)[0],cc(a,x[:,::-1],fv)[0],cc(a,x[::-1],fv)[0]] for _,a,x,_,fv in q]); T[f]=dict(n=len(q),right=int((c.argmax(1)==0).sum()),armcorr=c.mean(0).round(3).tolist()); print(f'{f:11s} n={len(q):2d} right way round {T[f]["right"]:2d}  arm-pattern match as is {c[:,0].mean():.2f}, mirrored E-W {c[:,1].mean():.2f}, mirrored N-S {c[:,2].mean():.2f}   ({q[0][3]}; median shift {np.median([np.hypot(*cc(a,x,fv)[1:])*fv/128 for _,a,x,_,fv in q]):.2f}")'); K+=q[:3]
        sys.stdout.flush()
    import pickle; pickle.dump((T,K),open(D(f'parity_{sys.argv[1]}.pkl'),'wb'))
    sys.exit()
import pickle; T,K={},[]
for i in range(3): u=pickle.load(open(D(f'parity_{i}.pkl'),'rb')); T.update(u[0]); K+=u[1]
K.sort(key=lambda q:list(PICK).index(q[0]))
json.dump(T,open(R('orientation_hubble.json'),'w'),indent=1); Z=190; W=5; H=int(np.ceil(len(K)/W)); I_=Image.new('L',(W*(2*Z+10),H*(Z+18)),255); dr=ImageDraw.Draw(I_)
def s8(a): a=a-np.median(np.r_[a[:8].ravel(),a[-8:].ravel()]); hi=np.percentile(a[30:98,30:98],99.3); return (255*np.arcsinh(6*np.clip(a/hi,0,1))/np.arcsinh(6)).astype(np.uint8)
for n,(f,a,x,h,_) in enumerate(K):
    m=rg.random()<.5; X0,Y0=n%W*(2*Z+10),n//W*(Z+18); dr.text((X0+2,Y0+3),f'{n} {f}  JWST | Hubble',fill=0)
    for c,p in enumerate((s8(a),s8(x))): p=p[14:114,14:114]; p=p[:,::-1] if m else p; I_.paste(Image.fromarray(p).resize((Z,Z),Image.BICUBIC),(X0+c*(Z+1),Y0+16))
I_.save(D('parity.png'))
