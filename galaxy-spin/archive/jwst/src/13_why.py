"""EXPLORATORY, after unblinding. Same field, same images: does being on the published list depend on the direction of spin? 'tables' | 'sheet' (blind check of clear GOODS-S spirals missing from the list) | 'mark FILE'"""
import json, numpy as np, pandas as pd
from scipy import stats; from scipy.spatial import cKDTree
from sample import *
assert os.path.exists(R('results.json')),'unblind first'
d=table(); d['s']=np.where(d.q>.5,1,-1); P=pd.read_parquet(D('cat','published.parquet')); T=cKDTree(X(P.ra.values,P.dec.values)); main=(P.n<=263).values
g=d[d.field=='GOODS-S'].copy(); dd,j=T.query(X(g.ra.values,g.dec.values)); on=dd<np.radians(.6/3600); g['list']=np.where(on,np.where(main[j],'263','hand'),'none'); g['near']=cKDTree(X(P.ra.values[main],P.dec.values[main])).query(X(g.ra.values,g.dec.values),k=3)[0][:,2]<np.radians(1/60)
if sys.argv[1]=='tables':
    O={}
    for nm,k in (('tightened cut',label(g)),('cut from the plan',label(g,each=0,peach=0))):
        for area,a in (('whole field',np.ones(len(g),bool)),("only within 1' of listed galaxies",g.near.values)):
            e=g[k&a]; t=pd.crosstab(e['list'],e.s).reindex(['263','hand','none']).fillna(0).astype(int).rename(columns={1:'CW',-1:'CCW'}); A=t.loc['263'].values; B=(t.loc['none']+t.loc['hand']).values; p=stats.fisher_exact([A,B])[1]; L=(t.loc['263']+t.loc['hand']).values; p2=stats.fisher_exact([L,t.loc['none'].values])[1]
            cw,cc=t.CW.sum(),t.CCW.sum(); print(f'== {nm}, {area}: {len(e)} spirals, CW {cw} CCW {cc} = {100*cw/(cw+cc):.1f} ± {50/np.sqrt(cw+cc):.1f}%'); print(t.T.to_string()); print(f"   listed among the 263: {100*t.CW['263']/cw:.0f}% of CW spirals, {100*t.CCW['263']/cc:.0f}% of CCW spirals, chance p={p:.4f}; with the hand-classified ones p={p2:.4f}"); O[nm+' | '+area]=dict(table=t.to_dict(),p263=float(p),pall=float(p2))
    e=g[label(g)]; print('== what listed and unlisted clear spirals look like (medians)'); print(e.assign(listed=e['list']=='263').groupby(['listed','s'])[['mag_auto','r50','ba','z','P']].median().round(2))
    e=g[label(g)&(g.mag_auto<22)]; t=pd.crosstab(e['list']=='263',e.s); print('== brighter than 22 mag only\n',t.to_string(),'p=%.4f'%stats.fisher_exact(t)[1]); O['mag<22']=float(stats.fisher_exact(t)[1]); json.dump(O,open(R('why.json'),'w'),indent=1)
    c=pd.read_csv(R('published_list_check.csv')); c=c[c.tab<3]; u=c[~c.ok]; print('== the',len(u),'listed galaxies our network leaves unlabelled: image missing in two bands',int(u.q.isna().sum()),', not clearly spiral',int((u.P<.5).sum()),'| paper CW share of the not-clearly-spiral',round((u[u.P<.5]['pub']>0).mean(),3),'of',int((u.P<.5).sum()))
elif sys.argv[1]=='sheet':
    import importlib.util as iu; src=open(os.path.join(ROOT,'src','08_eyecheck.py')).read().split("if __name__=='__main__':")[0]; exec(src)
    e=g[label(g)&(g['list']=='none')&g.near].sample(36,random_state=21); C=pd.read_parquet(D('cat','all.parquet')); rg=np.random.default_rng(int.from_bytes(os.urandom(8),'little')); m=rg.random(36)<.5; idx=[int(np.hypot(C.ra[C.mosaic==r.mosaic]-r.ra,C.dec[C.mosaic==r.mosaic]-r.dec).idxmin()) for r in e.itertuples()]
    pd.DataFrame(dict(s=e.s.values,mir=m,mag=e.mag_auto.values,z=e.z.values,ra=e.ra.values,dec=e.dec.values)).to_parquet(D('SEALED','eyekey_miss.pq')); sheet(list(zip(idx,e.mosaic)),'','miss',m); print('sheets 3')
else:
    c=json.load(open(sys.argv[2])); k=pd.read_parquet(D('SEALED','eyekey_miss.pq')); v=np.array([{'Z':1,'S':-1,'?':0}[c[str(i)]] for i in range(len(k))]); v=np.where(k.mir,-v,v); j=v!=0; print(f'clear to my eye {j.sum()} of {len(k)}; agree with network {(v==k.s)[j].sum()}; of these CW {(v>0).sum()} CCW {(v<0).sum()}'); json.dump(dict(shown=len(k),judged=int(j.sum()),agree=int((v==k.s)[j].sum()),cw=int((v>0).sum()),ccw=int((v<0).sum())),open(R('eyecheck_missing.json'),'w'))
