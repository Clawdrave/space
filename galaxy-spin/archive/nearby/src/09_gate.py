"""NULL GATE. Prints p-values only for the real labels: no signs, directions, amplitudes."""
import numpy as np, pandas as pd, json
from scipy import stats
from common import *; from dipole import *; from sample import *; from conditions import attach
out={}
m=load('mirror'); s=label(m); k=s!=0; r=analyse(m.ra[k].values,m.dec[k].values,s[k]); rr=load('real').reindex(m.index); s0=label(rr); both=(s0!=0)&(s!=0); flip=np.where(m.mir,-1,1)
print(f"G2 image-level 50/50 mirrored: N={r['N']} CW-CCW={r['ncw']-r['nccw']} ({(r['ncw']-r['nccw'])/r['N']**.5:+.2f} sigma)  A={r['A']:.4f} (null median {r['A_null']:.4f})  p={r['pA']:.3f}")
print(f"   same galaxy, mirrored vs not: label flips as it must in {(s[both]*flip[both]==s0[both]).mean():.5f} of {both.sum()}"); out['G2']=r; out['G2_consistency']=float((s[both]*flip[both]==s0[both]).mean())
d=load('real'); s=label(d); k=s!=0; d=attach(d[k].assign(s=s[k])); acc=k.mean(); print('accepted windings',k.sum(),f'of {len(k)} ({acc:.3f})'); print(d.region.value_counts().to_string())
def chi(g): n=g.count();c=g.mean();f=(c*n).sum()/n.sum(); x=(n*(c-f)**2/(1-f**2)).sum(); return x,len(n)-1
T={'camera region':d.groupby('region').s,'north vs south camera':d.groupby('north').s}
for c in ('psfsize_r','ell','e1','e2','airmass','galdepth_r','ebv','nexp_r','absb','mjd','est_petro_th50','mag_r_desi'):
    x=d[np.isfinite(d[c].astype(float))]; T[c]=x.groupby(pd.qcut(x[c].rank(method='first'),10,labels=False)).s
P={}
for c,g in T.items(): x,n=chi(g); P[c]=float(stats.chi2.sf(x,n))
thr=.01/len(P); print(f'G4 systematics, {len(P)} tests, fail threshold p<{thr:.5f}')
for c,p in P.items(): print(f'   {c:24s} p={p:.3f}','' if p>thr else '  <-- FAIL')
print('   min p %.3f; probability of a min this small from %d independent clean tests %.3f'%(min(P.values()),len(P),1-(1-min(P.values()))**len(P)))
out['G4']=P; out['accepted']=int(k.sum()); out['pass']=bool(min(P.values())>thr and r['pA']>.01); json.dump(out,open(R('gate.json'),'w'),default=float,indent=1); print('GATE PASS' if out['pass'] else 'GATE FAIL')
