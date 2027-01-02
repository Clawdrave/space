"""The same galaxies in two different mosaics must look the same, not mirrored. Includes COSMOS-Web (CDS tiles, stored mirrored and corrected by us) against PRIMER-COSMOS."""
import glob, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree; from scipy.ndimage import gaussian_filter as G
from common import *
ca,cb=np.arcsinh(2.4),np.arcsinh(64.); un=lambda u: np.sinh(u.astype(np.float32)/255*(ca+cb)-ca)/8
def arms(a): a=G(a.astype(float),1); return ((a-G(a,7))/(G(a,7)+.1))[28:100,28:100]
cc=lambda a,b: float(np.corrcoef(a.ravel(),b.ravel())[0,1]); X=lambda r,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
C=pd.read_parquet(D('cat','all.parquet')); W=pd.read_parquet(D('cat','cosmosweb.parquet'))
def load(k):
    if k=='cosmos-web':
        o=[]; 
        for f in sorted(glob.glob(D('cw','F277W_*.npz'))): z=np.load(f); o.append((W.ra.reindex(z['idx']).values,W.dec.reindex(z['idx']).values,np.full(len(z['idx']),np.nan),z['zf'],z['u8'] if 'u8' in z.files else pack(z['ims'])))
        return [np.concatenate([q[i] for q in o]) for i in range(5)]
    z=np.load(D('cut',k+'-f277w.npz')); d=C.loc[z['idx']]; return [d.ra.values,d.dec.values,np.clip(d.r50.values,.2,2),z['zf'],z['u8'] if 'u8' in z.files else pack(z['ims'])]
O={}
for a,b in (('gds-grizli-v7.2','gds-sw-grizli-v7.0'),('primer-uds-north-grizli-v7.2','primer-uds-south-grizli-v7.2'),('primer-cosmos-east-grizli-v7.0','primer-cosmos-west-grizli-v7.0'),('primer-cosmos-east-grizli-v7.0','cosmos-web'),('primer-cosmos-west-grizli-v7.0','cosmos-web')):
    A,B=load(a),load(b); d,j=cKDTree(X(B[0],B[1])).query(X(A[0],A[1])); k=np.where((d<np.radians(.25/3600))&(A[3]<.01)&(B[3][j]<.01))[0]; k=np.random.default_rng(1).permutation(k)[:300]
    if len(k)<5: print(a,b,'overlap too small',len(k)); continue
    c=[]
    for i in k: x,y=arms(un(A[4][i])),arms(un(B[4][j[i]])); c.append([cc(x,y),cc(x,y[:,::-1]),cc(x,y[::-1])])
    c=np.array(c); O[a+' | '+b]=dict(n=len(k),right=int((c.argmax(1)==0).sum()),corr=np.median(c,0).round(3).tolist()); print(f'{a} | {b}: {len(k)} shared galaxies, same way round {(c.argmax(1)==0).sum()}, median match as is {np.median(c[:,0]):.2f}, mirrored {np.median(c[:,1]):.2f}/{np.median(c[:,2]):.2f}',flush=True)
json.dump(O,open(R('orientation_overlaps.json'),'w'),indent=1)
