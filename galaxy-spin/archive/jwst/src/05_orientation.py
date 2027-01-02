"""Is every mosaic the right way round? Correlate our JWST cutouts with independent ground-based images (Pan-STARRS / Legacy via CDS hips2fits) as they are and mirrored. No winding information is used."""
import io, time, glob, json, requests, warnings, numpy as np, pandas as pd, concurrent.futures as cf
from astropy.io import fits; from scipy.ndimage import gaussian_filter
from common import *
warnings.filterwarnings('ignore'); S=requests.Session(); S.headers['User-Agent']='generic-python-client'; cc=lambda a,b: float(np.corrcoef(a.ravel(),b.ravel())[0,1]); V=['CDS/P/DESI-Legacy-Surveys/DR10/i','CDS/P/PanSTARRS/DR1/i','CDS/P/PanSTARRS/DR1/r']
def ext(r,d,fov):
    for h in V:
        try: f=fits.open(io.BytesIO(S.get('https://alasky.cds.unistra.fr/hips-image-services/hips2fits',params=dict(hips=h,width=64,height=64,fov=fov/3600,projection='TAN',coordsys='icrs',ra=r,dec=d,format='fits'),timeout=40).content))[0]
        except Exception: continue
        x=np.asarray(f.data,float); 
        if np.isfinite(x).mean()>.98 and np.nanstd(x)>0:
            hd=f.header; cd2=hd.get('CD2_2',hd.get('CDELT2')); cd1=hd.get('CD1_1',hd.get('CDELT1')); x=np.nan_to_num(x,nan=np.nanmedian(x)); x=x[::-1] if cd2>0 else x; x=x[:,::-1] if cd1>0 else x; return h,x   # North up, East left
    return None,None
C=pd.read_parquet(D('cat','all.parquet')); done=D('orientation.json'); O=json.load(open(done)) if os.path.exists(done) else {}
for p in sorted(glob.glob(D('cut','*.npz'))):
    k=os.path.basename(p)[:-4]
    if k in O or k.startswith('PUB') or 'tmp' in k: continue
    z=np.load(p); d=C.loc[z['idx']]; ok=(z['zf']<.01)&(d.mag_auto<20.8).values&(d.r50>.55).values&(d.ba<.9).values; I=np.where(ok)[0]; I=np.random.default_rng(5).permutation(I)[:16]; im=ims(z); R_=[]
    def one(i):
        r=d.iloc[i]; fov=9*np.clip(r.r50,.2,2); h,x=ext(r.ra,r.dec,fov)
        if x is None: return None
        a=im[i].astype(float); a=gaussian_filter(np.clip(a,-.1,3),.5/(fov/128)).reshape(64,2,64,2).mean((1,3)); return [cc(f(a),x) for f in (lambda q:q,lambda q:q[:,::-1],lambda q:q[::-1],lambda q:q[::-1,::-1])]
    with cf.ThreadPoolExecutor(3) as P: R_=[r for r in P.map(one,I) if r]
    R_=np.array(R_)
    if len(R_)==0: print(k,'no external image'); continue
    O[k]=dict(n=len(R_),right_way=int((R_.argmax(1)==0).sum()),mean_corr=R_.mean(0).round(3).tolist(),det=float(z['det'])); print(k,O[k],flush=True); json.dump(O,open(done,'w'),indent=1)
