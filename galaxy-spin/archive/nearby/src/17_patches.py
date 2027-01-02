"""Is the patchiness of the sky map (12-degree discs) what coin tosses give? Compares strongest patch and overall scatter with random-flip mocks."""
import numpy as np, pandas as pd, json
from common import *; from dipole import *
d=pd.read_parquet(R('labelled_spirals.parquet')); f=Fit(d.ra.values,d.dec.values,32); v=np.stack([np.bincount(f.ix,vec(d.ra.values,d.dec.values)[:,k])/f.N for k in range(3)],1); v/=np.linalg.norm(v,axis=1)[:,None]
K=((v@v.T)>np.cos(np.radians(12))).astype(np.float32); Ns=np.sqrt(K@f.N); z=lambda S:(K@S)/Ns; o=z(np.bincount(f.ix,d.s.values.astype(float))); rg=np.random.default_rng(6); N=f.N.astype(int); M=2*rg.binomial(N,.5,size=(1000,len(N)))-N; Z=(M.astype(np.float32)@K)/Ns
mx=np.abs(Z).max(1); sd=Z.std(1); r=dict(max_obs=float(np.abs(o).max()),max_mock=[float(x) for x in np.percentile(mx,[2.5,50,97.5])],p_max=float((mx>=np.abs(o).max()).mean()),sd_obs=float(o.std()),sd_mock=[float(x) for x in np.percentile(sd,[2.5,50,97.5])],p_sd=float((sd>=o.std()).mean())); print(r); json.dump(r,open(R('patches.json'),'w'),indent=1)
