import numpy as np, pandas as pd, time
from scipy import stats
from common import *; from dipole import *
t=pd.read_parquet(D('targets.parquet')); t=t[t.cand].sample(100000,random_state=0); ra,dec=t.ra.values,t.dec.values; rg=np.random.default_rng(5); n=vec(ra,dec)
f=Fit(ra,dec,16); print('pixels',len(f.N),'cells',f.ncell,'null sigma(A) per axis',np.sqrt(np.diag(f.cov))[1:].round(5))
b=f.mocks(4000,1); print('mock cov / analytic cov diag',(np.cov(b.T).diagonal()/f.cov.diagonal()).round(3))
ref=np.sort(np.linalg.norm(f.mocks(10000,2)[:,1:],axis=1)); P=[]
for i in range(400): s=np.where(rg.random(len(ra))<.5,1,-1); P.append(1-np.searchsorted(ref,f.solve(s)['A'])/1e4)
print('p-value uniformity KS p =',round(stats.kstest(P,'uniform').pvalue,3))
for A in (.01,.02):
    for m in (0,.01):
        d=vec(63,-39); V=[];M=[]
        for i in range(150): s=np.where(rg.random(len(ra))<.5+m+A*(n@d),1,-1); r=f.solve(s); V.append(r['v']);M.append(r['m'])
        V=np.array(V); print(f'inject A={A} m={m}: A along axis {(V@d).mean():.5f} +- {(V@d).std()/150**.5:.5f}, off-axis {np.abs(V.mean(0)-(V@d).mean()*d).max():.5f}, m {np.mean(M):.5f}')
g=Fit(ra,dec,16,mono=False); s=np.where(rg.random(len(ra))<.51,1,-1); r=g.solve(s); print('dipole-only fit with pure 1% handedness bias, no real dipole: fake A =',round(r['A'],4),'chi2(3) =',round(r['chi2'],1),'axis',np.round(radec(r['v']),1))
s=np.where(rg.random(len(ra))<.5,1,-1); t0=time.time(); o=analyse(ra,dec,s); print({k:(round(v,5) if isinstance(v,float) else v) for k,v in o.items() if k!='v'},round(time.time()-t0,1),'s')
