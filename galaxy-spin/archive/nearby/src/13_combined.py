"""EXPLORATORY (not pre-registered): this work + Jia+2023 galaxies not already in it, one label per galaxy."""
import json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits
from common import *; from dipole import *
d=pd.read_parquet(R('labelled_spirals.parquet')); h=fits.open(D('jia2023','pre_desi.fits'),memmap=True)[1].data; cw,ac=np.array(h['P_CW'],float),np.array(h['P_ACW'],float); k=(cw>.7)|(ac>.7); ra,dec,s=np.array(h['RA'],float)[k],np.array(h['DEC'],float)[k],np.where(cw>.7,1,-1)[k]
dd,_=cKDTree(vec(d.ra,d.dec)).query(vec(ra,dec)); new=dd>np.radians(2/3600); print('Jia spirals',k.sum(),'not in this sample',new.sum())
o=analyse(np.r_[d.ra,ra[new]],np.r_[d.dec,dec[new]],np.r_[d.s,s[new]].astype(float)); print({a:(round(b,4) if isinstance(b,float) else b) for a,b in o.items() if a!='v'})
# pair correlation: do neighbours share spin? (the local tidal effect the block errors protect against)
x=d[d.z.between(.01,.15)]; from astropy.cosmology import Planck18; zz=np.linspace(.005,.2,500); r=np.interp(x.z,zz,Planck18.comoving_distance(zz).value); v=vec(x.ra.values,x.dec.values); t=cKDTree(v); S=x.s.values; res=[]
for lo,hi in ((0,.1),(.1,.3),(.3,1.),(1.,2.)):
    pr=t.query_pairs(np.radians(hi),output_type='ndarray'); a=np.linalg.norm(v[pr[:,0]]-v[pr[:,1]],axis=1)>np.radians(lo); pr=pr[a]; c=(S[pr[:,0]]*S[pr[:,1]]).mean(); res.append(dict(lo=lo,hi=hi,pairs=len(pr),c=float(c),se=float(len(pr)**-.5))); print(f'  pairs {lo}-{hi} deg: {len(pr)}  <s1 s2> = {c:+.5f} ± {len(pr)**-.5:.5f}')
json.dump(dict(fit=o,pairs=res,new=int(new.sum())),open(R('combined.json'),'w'),default=float,indent=1)
