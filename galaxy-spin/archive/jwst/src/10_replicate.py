"""Galaxy-by-galaxy test of the published GOODS-S list. Run only after 09_unblind.py.
published table 1 = counterclockwise (105), 2 = clockwise (158), 3/4 = extra galaxies classified by hand in the paper (29 CCW / 53 CW) and left out of its statistic.
Three judges: the paper (Ganalyzer), our network (never saw JWST in training), and blind eye calls on randomly mirrored pictures."""
import json, glob, numpy as np, pandas as pd
from scipy import stats
from common import *
assert os.path.exists(R('results.json')),'unblind first'
T,P_=.4,.5; p=pd.read_parquet(D('cat','published.parquet')); L=pd.read_csv(D('SEALED_shamir_list.csv')).set_index('n'); p['tab']=L.table.reindex(p.n).values; assert np.allclose(L.dec.reindex(p.n).values,p.dec,atol=3e-3)
p['pub']=p.tab.map({1:-1,2:1,3:-1,4:1}); S=[]
for f in glob.glob(D('SEALED','PUB-*.parquet')):
    t=pd.read_parquet(f); t=t[t.zf<.02].set_index('idx'); t['band']=f.rsplit('-',1)[1][:5]; S.append(t)
S=pd.concat(S); b=S.groupby([S.index,'band'])[['cw','ccw','oth','mcw','mccw','moth']].mean().reset_index(names=['idx','band']); b['q']=b.cw/(b.cw+b.ccw); b['qm']=b.mcw/(b.mcw+b.mccw); b['P']=1-b.oth
for k in ('f200w','f277w','f444w'): g=b[b.band==k].set_index('idx'); p['q_'+k],p['P_'+k]=g.q.reindex(p.index),g.P.reindex(p.index)
m=b.groupby('idx')[['q','qm','P']].mean(); p['q'],p['qm'],p['P']=m.q.reindex(p.index),m.qm.reindex(p.index),m.P.reindex(p.index)
Q=p[['q_f200w','q_f277w','q_f444w']]; nb=Q.notna().sum(1); same=((Q>.5).sum(1)==nb)|((Q>.5).sum(1)==0); p['ok']=(nb>=2)&same&((p.q-.5).abs()>T)&(p.P>P_)&((p.q+p.qm-1).abs()<.1); p['net']=np.where(p.q>.5,1,-1); out={}
def sh(n,k,who='pub'): c=int((p[who][k]==1).sum()); N=int(k.sum()); out[n]=[c,N-c]; print(f'{n:58s} CW {c:3d} CCW {N-c:3d}  share {100*c/max(N,1):.1f} ± {50/max(N,1)**.5:.1f}%  p={stats.binomtest(c,N).pvalue if N else 1:.3f}')
main=p.tab.isin([1,2])
print('== the 263 published galaxies'); sh('paper, all 263',main); sh('paper, the ones our network labels confidently',main&p.ok); sh('OUR NETWORK on those same galaxies',main&p.ok,'net'); sh('paper, the ones our network will not label',main&~p.ok)
def conf(n,k,a,b): x=pd.crosstab(p[a][k],p[b][k]).reindex(index=[-1,1],columns=[-1,1]).fillna(0).astype(int); ag=int(x.values.trace()); N=int(x.values.sum()); off=[int(x.loc[-1,1]),int(x.loc[1,-1])]; out[n]=dict(N=N,agree=ag,ccw_to_cw=off[0],cw_to_ccw=off[1]); print(f'{n}: agree {ag}/{N} = {ag/max(N,1):.3f}; {a} CCW but {b} CW: {off[0]}; {a} CW but {b} CCW: {off[1]}; one-sided errors p={stats.binomtest(off[0],sum(off)).pvalue if sum(off) else 1:.3f}')
conf('paper vs network (263)',main&p.ok,'pub','net'); conf('paper vs network (82 hand-classified)',~main&p.ok,'pub','net'); sh('network on the 82 left out',~main&p.ok,'net'); sh('paper on the 82 left out',~main)
for t in (.2,.45): k=main&(nb>=2)&same&((p.q-.5).abs()>t)&(p.P>P_); conf(f'paper vs network, confidence {t}',k,'pub','net')
if os.path.exists(D('calls_pub.json')):
    c=json.load(open(D('calls_pub.json'))); k=pd.read_parquet(D('SEALED','eyekey_pub.pq')).iloc[:len(c)]; v=np.array([{'Z':1,'S':-1,'?':0}[c[str(i)]] for i in range(len(k))]); v=np.where(k.mir,-v,v); p['eye']=pd.Series(v,index=k.row.values).reindex(p.index).fillna(0).astype(int); print('== blind eye calls on a random',len(c)); print('judgeable',int((p.eye!=0).sum())); out['eye_shown'],out['eye_judged']=len(c),int((p.eye!=0).sum())
    sh('eye, judgeable ones',p.eye!=0,'eye'); sh('paper, same galaxies',p.eye!=0); conf('eye vs network',(p.eye!=0)&p.ok,'eye','net'); conf('eye vs paper',p.eye!=0,'eye','pub')
    w=p[(p.eye!=0)&(p.eye!=p['pub'])]; print('eye differs from paper, n =',w.n.tolist(),'| network sides with eye on',int(((w.net==w.eye)&w.ok).sum()),'with paper on',int(((w.net==w['pub'])&w.ok).sum()))
p[['n','ra','dec','tab','pub','q','P','ok','net']+(['eye'] if 'eye' in p else [])].to_csv(R('published_list_check.csv'),index=False,float_format='%.5f'); json.dump(out,open(R('replication.json'),'w'),indent=1)
