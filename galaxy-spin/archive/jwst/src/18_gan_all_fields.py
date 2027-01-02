"""Follow-up luck check: the same program on all 3,917 clear spirals of the seven fields (two-band pictures), 8 views each. Is the code bias the same everywhere, and are clockwise spirals easier to detect anywhere but GOODS-S?"""
import glob, json, numpy as np, pandas as pd
from common import *
sys.path.insert(0,os.path.join(ROOT,'src'))
from gan import *
from sample import table, label
d=table(); d=d[label(d)].copy().reset_index(drop=True); d['spin']=np.where(d.q>.5,1,-1); C_=pd.read_parquet(D('cat','all.parquet')); key=[c for c in ('idx','cat_idx') if c in d.columns]
if key: d['i']=d[key[0]].values
else:
    d['i']=-1
    for m in d.mosaic.unique():
        from scipy.spatial import cKDTree
        k=d.mosaic==m; c=pd.read_parquet(D('cat','cosmosweb.parquet')) if m=='cosmos-web' else C_[C_.mosaic==m]; c=c[c.ra.notna()]; cs=np.cos(np.radians(d.dec[k].mean())); s,j=cKDTree(np.c_[c.ra*cs,c.dec]).query(np.c_[d.ra[k]*cs,d.dec[k]]); assert s.max()<.3/3600,(m,s.max()*3600); d.loc[k,'i']=c.index.values[j]
S=np.zeros((len(d),128,128),np.float16); n=np.zeros(len(d))
for m in d.mosaic.unique():
    k=d.index[d.mosaic==m]; pos=pd.Series(k,index=d.i[k])
    for p in sorted(glob.glob(D('cw','*.npz')) if m=='cosmos-web' else glob.glob(D('cut',m+'-*.npz'))):
        if 'tmp' in p or '.pk' in p: continue
        z=np.load(p); w=np.flatnonzero(np.isin(z['idx'],pos.index)&(z['zf']<.02))
        if not len(w): continue
        u=(np.sinh(z['u8'][w].astype(np.float32)/255*(np.arcsinh(2.4)+np.arcsinh(64.))-np.arcsinh(2.4))/8 if 'u8' in z.files else z['ims'][w].astype(np.float32)); t=pos.reindex(z['idx'][w]).values.astype(int); S[t]+=u; n[t]+=1
print('spirals',len(d),'with pictures',int((n>0).sum()),'two bands',int((n==2).sum()))
S=np.float32(S); S=np.floor(255*np.clip(np.arcsinh(6*np.clip(S/np.maximum(n,1)[:,None,None],0,None))/np.arcsinh(6),0,1)).astype(np.float32); V=many(lambda g:[analyse(view(g,*v)) for v in VIEWS],list(S)); A=np.array([[rule_pooled(o) for o in r] for r in V]); ap=d.spin.values[:,None]*np.array([1]*4+[-1]*4); ok=A==ap; rg=np.random.default_rng(2); O={}
d['det']=ok.mean(1); d['cw']=(ok&(ap>0)).sum(1); d['cc']=(ok&(ap<0)).sum(1)
def line(nm,e):
    k=rg.integers(0,len(e),(3000,len(e))); a,b=e.cw.values,e.cc.values; r=a.sum()/b.sum(); R_=a[k].sum(1)/b[k].sum(1); g=e[e.spin>0].det,e[e.spin<0].det; gap=g[0].mean()-g[1].mean(); se=np.hypot(g[0].sem(),g[1].sem()); print(f'{nm:22s} n={len(e):5d} code bias b={r:.3f} [{np.percentile(R_,2.5):.3f}, {np.percentile(R_,97.5):.3f}] -> even sky reads {100*r/(1+r):.1f}% CW | detectability, all views: truly CW {100*g[0].mean():.1f}%, truly CCW {100*g[1].mean():.1f}%, gap {100*gap:+.1f} ± {100*se:.1f} ({gap/se:+.1f} sigma)'); O[nm]=dict(n=len(e),b=r,lo=float(np.percentile(R_,2.5)),hi=float(np.percentile(R_,97.5)),gap=float(gap),se=float(se))
for f,e in d.groupby('field'): line(f,e)
line('six other fields',d[d.field!='GOODS-S']); line('all seven',d); V_=os.environ.get('GAN_VARIANT',''); json.dump(O,open(R(f'followup_all_fields_{V_}.json'),'w'),indent=1)
