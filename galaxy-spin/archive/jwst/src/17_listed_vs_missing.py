"""Follow-up test 5: do the listed and the missing clear GOODS-S spirals differ in anything besides direction? Includes a check that the missing ones lie inside the three-colour JADES area the paper could use."""
import json, numpy as np, pandas as pd
from scipy import stats; from scipy.spatial import cKDTree
from common import *
GB=os.environ.get('GAN_BULK',os.path.abspath(os.path.join(BULK,'..','ganalyzer'))); d=pd.read_parquet(os.path.join(GB,'gal.parquet')); P=pd.read_csv(os.path.join(GB,'paper_tables.csv')); O={}
def xyz(ra,dec): a,b=np.radians(ra),np.radians(dec); return np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],1)
s=d[d.kind=='spiral'].copy(); L=pd.read_parquet(D('cat','published.parquet')); L=L[L.n<=263]; s['listed']=cKDTree(xyz(L.ra.values,L.dec.values)).query(xyz(s.ra.values,s.dec.values))[0]<np.radians(.6/3600); s['sb']=s.mag_auto+2.5*np.log10(2*np.pi*s.r50**2); s['clar']=abs(s.q-.5)
def tab(e,n): t=pd.crosstab(e.listed,e.spin).reindex(index=[True,False],columns=[1,-1]).fillna(0).astype(int); p=stats.fisher_exact(t)[1]; c=t.sum(); f=t.loc[True]/c; print(f'{n}: listed {t.loc[True].tolist()} missing {t.loc[False].tolist()} (CW, CCW) -> on the list {100*f[1]:.0f}% of CW, {100*f[-1]:.0f}% of CCW, ratio {f[1]/f[-1]:.2f}, p={p:.4f}; all together {100*c[1]/c.sum():.1f} ± {50/c.sum()**.5:.1f}% CW'); O[n]=dict(listed=t.loc[True].tolist(),missing=t.loc[False].tolist(),ratio=float(f[1]/f[-1]),p=float(p),all=c.tolist())
def logit(X,y):
    X=np.c_[np.ones(len(X)),X]; b=np.zeros(X.shape[1])
    for _ in range(40): m=1/(1+np.exp(-X@b)); H=X.T@(X*(m*(1-m))[:,None]); b=b+np.linalg.solve(H,X.T@(y-m))
    return b,np.sqrt(np.diag(np.linalg.inv(H)))
m=s[s.primary_cut]; tab(m,'all 324'); tab(m[m['cov']],'324, only inside the three-colour area'); tab(m[~m['cov']],'324, outside it (could not be listed)'); tab(s[s['cov']],'plan cut, inside the area')
e=m[m['cov']].copy(); F=dict(mag_auto='brightness (mag)',r50='half-light radius (arcsec)',ba='axis ratio (1 = face-on)',z='redshift',sb='surface brightness (mag/arcsec2)',spiral_prob='spiral probability',clar='direction clarity'); print('\nmedians inside the area      listed CW  listed CCW  missing CW  missing CCW | listed vs missing p | CW vs CCW p')
for k,nm in F.items(): g=[e[(e.listed==a)&(e.spin==b)][k] for a in (True,False) for b in (1,-1)]; p1=stats.mannwhitneyu(e[e.listed][k],e[~e.listed][k])[1]; p2=stats.mannwhitneyu(e[e.spin>0][k],e[e.spin<0][k])[1]; print(f'{nm:32s}'+'  '.join(f'{v.median():9.3f}' for v in g)+f' | {p1:.4f} | {p2:.3f}'); O['prop '+k]=dict(medians=[float(v.median()) for v in g],p_listed=float(p1),p_spin=float(p2))
Z=e[list(F)].apply(lambda v:(v-v.mean())/v.std()).values; sp=(e.spin.values>0).astype(float)[:,None]; y=e.listed.values.astype(float)
for nm,X in (('direction alone',sp),('direction + all seven properties',np.c_[sp,Z])): b,se=logit(X,y); p=2*stats.norm.sf(abs(b[1]/se[1])); print(f'{nm}: odds of being listed if CW x{np.exp(b[1]):.2f} [{np.exp(b[1]-1.96*se[1]):.2f}, {np.exp(b[1]+1.96*se[1]):.2f}], p={p:.4f}'); O['logit '+nm]=dict(odds=float(np.exp(b[1])),lo=float(np.exp(b[1]-1.96*se[1])),hi=float(np.exp(b[1]+1.96*se[1])),p=float(p))
h=.4844/.5156; r=O['324, only inside the three-colour area']['ratio']; print(f'human eye, Galaxy Zoo: clockwise/counterclockwise pick-up ratio {h:.3f} (fewer clockwise). Published list: {r:.2f} (more clockwise)'); O['human_ratio']=h; json.dump(O,open(R('followup_listed_missing.json'),'w'),indent=1)
