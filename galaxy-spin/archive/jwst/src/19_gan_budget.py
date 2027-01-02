"""Follow-up: does the published list follow the program's output, and what adds up to its clockwise lean? Uses the 266 clear spirals inside the three-colour area and the full-mosaic run."""
import importlib, json, pickle, numpy as np, pandas as pd
from scipy import stats; from scipy.spatial import cKDTree
G5=importlib.import_module('15_gan_tests'); from gan import *; from common import *
GB=G5.GB; xyz=G5.xyz; O={}
d=pd.read_parquet(os.path.join(GB,'gal.parquet')); G=pickle.load(open(os.path.join(GB,'gal.pkl'),'rb')); C_=pd.read_parquet(D('cat','published.parquet')); C_=C_[C_.n<=263]
s=d[(d.kind=='spiral')&d.primary_cut.fillna(False).astype(bool)&d['cov']].copy(); s['listed']=cKDTree(xyz(C_.ra.values,C_.dec.values)).query(xyz(s.ra.values,s.dec.values))[0]<np.radians(.6/3600)
A=np.array([[rule_pooled(o) for o in G5.views((G[i],None))] for i in s.index]); ap=s.spin.values[:,None]*np.array([1]*4+[-1]*4); s['lab']=A[:,0]; s['right']=A[:,0]==s.spin; s['det']=(A==ap).mean(1)
print('clear spirals the paper could use:',len(s),'| real split CW',int((s.spin>0).sum()),'CCW',int((s.spin<0).sum())); c=(s.lab>0).sum(),(s.lab<0).sum(); r=(s.right&(s.spin>0)).sum(),(s.right&(s.spin<0)).sum(); print('program on the real picture: labels CW',*c,'= %.1f%%'%(100*c[0]/sum(c)),'; correct ones',*r,'= %.1f%%'%(100*r[0]/sum(r))); L=s[s.listed]; print('published list, same galaxies: CW',int((L.spin>0).sum()),'CCW',int((L.spin<0).sum()),'= %.1f%%'%(100*(L.spin>0).mean()))
t=pd.crosstab(s.right,s.listed); print('listed if the program labels it: %.0f%%, if not: %.0f%%, p=%.4f'%(100*s.listed[s.right].mean(),100*s.listed[~s.right].mean(),stats.fisher_exact(t)[1])); O['listed_if_labelled']=[float(s.listed[s.right].mean()),float(s.listed[~s.right].mean()),float(stats.fisher_exact(t)[1])]
g=s[s.spin>0].det,s[s.spin<0].det; rg=np.random.default_rng(4); gap=g[0].mean()-g[1].mean(); z=np.array([(lambda q:s.det.values[q].mean()-s.det.values[~q].mean())(rg.permutation(s.spin.values>0)) for _ in range(5000)]); print('detectability averaged over 8 views (code bias cancels): truly CW %.1f%%, truly CCW %.1f%%, gap %.1f points, chance p=%.3f'%(100*g[0].mean(),100*g[1].mean(),100*gap,np.mean(abs(z)>=abs(gap)))); O['gap']=[float(gap),float(np.mean(abs(z)>=abs(gap)))]
def logit(X,y):
    X=np.c_[np.ones(len(X)),X]; b=np.zeros(X.shape[1])
    for _ in range(40): m=1/(1+np.exp(-X@b)); H=X.T@(X*(m*(1-m))[:,None]); b=b+np.linalg.solve(H,X.T@(y-m))
    return b,np.sqrt(np.diag(np.linalg.inv(H)))
y=s.listed.values.astype(float); sp=(s.spin.values>0).astype(float)
for nm,X in (('direction only',sp[:,None]),('direction + program detectability',np.c_[sp,s.det])): b,e=logit(X,y); print(f'{nm}: odds of being listed if CW x{np.exp(b[1]):.2f} [{np.exp(b[1]-1.96*e[1]):.2f}, {np.exp(b[1]+1.96*e[1]):.2f}] p={2*stats.norm.sf(abs(b[1]/e[1])):.4f}'); O['logit '+nm]=[float(np.exp(b[1])),float(2*stats.norm.sf(abs(b[1]/e[1])))]
m=pd.read_parquet(os.path.join(GB,'mosaic_v2025.parquet')); I=G5.I; x,yy=I.xy(C_.ra.values,C_.dec.values); k=cKDTree(m[['x','y']].values); dd,j=k.query(np.c_[x,yy]); hit=dd<20; lab=m.c0.values; print('mosaic: objects',len(m),', given a direction',int((lab!=0).sum()),'| of the 263, found as an object',int(hit.sum()),', given a direction',int((lab[j[hit]]!=0).sum()),'| given a direction but not listed',int((lab!=0).sum()-len(set(j[hit][lab[j[hit]]!=0]))))
pub=pd.read_csv(os.path.join(GB,'paper_tables.csv')); big=np.median(m.pix.values[j[hit]]); print('median size of listed objects',int(big),'px, of all labelled',int(np.median(m.pix[lab!=0])),'px; objects given a direction and at least as large as the listed median',int(((lab!=0)&(m.pix>=big)).sum()))
for a,b in ((158,105),(156,105)):
    for p0,w in ((.5,'even sky'),(.509,'code bias, all fields'),(.524,'code bias, full mosaic')): print(f'{a}:{b} against {w} ({100*p0:.1f}%): p={stats.binomtest(a,a+b,p0).pvalue:.4f}'); O[f'{a}:{b} vs {p0}']=float(stats.binomtest(a,a+b,p0).pvalue)
json.dump(O,open(R('followup_budget.json'),'w'),indent=1)
