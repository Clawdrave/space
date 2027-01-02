"""Everything that may be looked at while directions are sealed. Prints agreement rates, counts and p-values, never a CW count, a sign or an axis."""
import json, numpy as np, pandas as pd
from scipy import stats
from sample import *; from dipole import Fit,vec
d=table(); rg=np.random.default_rng(77); out=dict(d.attrs); print('scored in two bands',len(d),d.attrs); d['ok']=label(d)
cS,cL=(d.qS-.5).abs()>TAU,(d.qL-.5).abs()>TAU; both=cS&cL&(d.PS>PSP)&(d.PL>PSP); ag=(d.qS>.5)==(d.qL>.5)
print('CROSS-BAND: confident in both bands %d, same direction %.4f'%(both.sum(),ag[both].mean())); out['xband']=float(ag[both].mean()); out['xband_n']=int(both.sum())
for a,b in ZB: k=both&(d.z>a)&(d.z<=b); print(f'   z {a}-{b}: n={k.sum()} agree {ag[k].mean():.4f}'); out[f'xband_z{a}']=[int(k.sum()),float(ag[k].mean())]
for f in ORDER: k=both&(d.field==f); print(f'   {f}: n={k.sum()} agree {ag[k].mean():.4f}'); out[f'xband_{f}']=[int(k.sum()),float(ag[k].mean())]
for t in (.2,.3,.4,.45): k=(cS*0+((d.qS-.5).abs()>t)&((d.qL-.5).abs()>t)&(d.PS>PSP)&(d.PL>PSP)); print(f'   tau {t}: n={k.sum()} agree {ag[k].mean():.4f}')
print('MIRROR: mean |q(I)+q(mirror)-1| = %.4f over all, %.4f over accepted'%((d.q+d.qm-1).abs().mean(),(d.q+d.qm-1)[d.ok].abs().mean()))
e=d[d.ok]; print('ACCEPTED',len(e),e.field.value_counts().reindex(ORDER).to_dict(),'z>1: %d  z>1.5: %d  z>3: %d  no z: %d'%((e.z>1).sum(),(e.z>1.5).sum(),(e.z>3).sum(),e.z.isna().sum())); out['accepted']=e.field.value_counts().reindex(ORDER).fillna(0).astype(int).to_dict(); out['N']=len(e)
s=np.where(e.q>.5,1.,-1.); sm=np.where(e.qm>.5,1.,-1.); ra,dec=e.ra.values,e.dec.values; f=Fit(ra,dec,16); h=rg.random(len(e))<.5
mk=f.mocks(20000,5); An=np.linalg.norm(mk[:,1:],axis=1); r=f.solve(np.where(h,s*rg.choice([-1.,1.],len(s))*0+sm,s)*1.); pm=(An>=r['A']).mean(); pM=(np.abs(mk[:,0])>=abs(r['m'])).mean(); print('NULL: random half of the images mirrored: p(A)=%.3f p(M)=%.3f; every mirrored label flipped: %.4f'%(pm,pM,(s==-sm).mean())); out['mirror_null']=[float(pm),float(pM)]
print('NOISE: sigma(M)=%.4f, typical A from noise %.4f, A for 3 sigma %.4f; sigma of A along GOODS-S axis %.4f'%(f.cov[0,0]**.5,np.median(An),np.quantile(An,.9973),np.sqrt(vec(53.13,-27.83)@f.cov[1:,1:]@vec(53.13,-27.83)))); out['sM']=float(f.cov[0,0]**.5); out['A_noise']=float(np.median(An))
n=f.N.astype(int); g=vec(53.13,-27.83)
for M,A in ((.05,0),(0,.1),(0,.05),(.05,.1)):
    p=.5+M+A*(f.X[:,1:]@g); y=2*rg.binomial(n,np.clip(p,0,1),size=(4000,len(n)))/n-1; b=(y@f.P.T)/2; print(f'INJECT M={M} A={A} (axis through GOODS-S): recovered M={b[:,0].mean():.4f} A along axis={(b[:,1:]@g).mean():.4f}, 3-sigma dipole detections {100*(np.linalg.norm(b[:,1:],axis=1)>np.quantile(An,.9973)).mean():.0f}%'); out[f'inj_{M}_{A}']=[float(b[:,0].mean()),float((b[:,1:]@g).mean())]
# direction-blind systematics: p-values only
T={}; y=s>0
for k,v in dict(mag=e.mag_auto,r50=e.r50,ba=e.ba,band_gap=(e.qS-e.qL).abs(),confidence=(e.q-.5).abs(),P=e.P,z=e.z).items(): v=v.astype(float); g_=v.notna(); T[k]=stats.mannwhitneyu(v[g_&y],v[g_&~y]).pvalue
ct=pd.crosstab(e.mosaic.where(e.field!='x'),y); ct=ct[ct.sum(1)>=20]
for q in ORDER:   # two mosaics of the same field must agree
    m=e.field==q; c=pd.crosstab(e.mosaic[m],y[m]); c=c[c.sum(1)>=15]
    if len(c)>1: T['mosaics in '+q]=stats.chi2_contingency(c)[1]
print('SYSTEMATICS p-values',{k:round(float(v),3) for k,v in T.items()},'fail below',round(.01/len(T),5)); out['sys']={k:float(v) for k,v in T.items()}; out['sys_ok']=bool(min(T.values())>.01/len(T))
json.dump(out,open(R('gate.json'),'w'),indent=1)
