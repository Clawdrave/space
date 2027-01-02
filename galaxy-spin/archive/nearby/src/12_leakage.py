"""How big a FAKE dipole does a uniform handedness bias create if the monopole is not fitted? Synthetic spins on real footprints."""
import numpy as np, pandas as pd, json
from common import *; from dipole import *
rg=np.random.default_rng(11); g=pd.read_csv(D('jia2023','reduced_gz1.csv'),usecols=['ra','dec']).sample(45000,random_state=0); t=pd.read_parquet(D('targets.parquet')); t=t[t.cand].sample(45000,random_state=0); out=[]
for nm,ra,dec in (('SDSS / Galaxy Zoo 1 footprint',g.ra.values,g.dec.values),('Full Legacy footprint (this work)',t.ra.values,t.dec.values)):
    f0=Fit(ra,dec,16,mono=False); f1=Fit(ra,dec,16)
    for bias in (0,.01,.016):
        A0=[];X0=[];A1=[];X1=[];ax=[]
        for i in range(200):
            s=np.where(rg.random(len(ra))<.5+bias,1.,-1.); y=f0.y(s); v=f0.beta(y); A0.append(np.linalg.norm(v)); X0.append(v@np.linalg.solve(f0.cov,v)); ax.append(v); v=f1.beta(y)[1:]; A1.append(np.linalg.norm(v)); X1.append(v@np.linalg.solve(f1.cov[1:,1:],v))
        r,dd=radec(np.mean(ax,0)); s0=sig(stats.chi2.sf(np.mean(X0),3)); s1=sig(stats.chi2.sf(np.mean(X1),3)); out.append(dict(footprint=nm,bias=bias,A_dipole_only=np.mean(A0),sig_dipole_only=s0,A_joint=np.mean(A1),sig_joint=s1,ra=float(r),dec=float(dd)))
        print(f'{nm:36s} bias {bias:.3f}: dipole-only A={np.mean(A0):.4f} ({s0:.1f} sigma) toward RA {r:.0f} Dec {dd:.0f} | joint monopole+dipole A={np.mean(A1):.4f} ({s1:.1f} sigma)')
json.dump(out,open(R('leakage.json'),'w'),default=float,indent=1)
