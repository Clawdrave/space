"""Opens the real directions. Refuses to run unless the gate and eye check passed. 'fake M A' replaces directions by simulated ones (A along GOODS-S) for a dry run on made-up positions or the real table."""
import json, numpy as np, pandas as pd
from scipy import stats; from scipy.spatial import cKDTree
from sample import *; from dipole import radec,gal,upper
GS=X(np.array([53.13]),np.array([-27.83]))[0]; SOUTH,NORTH=('GOODS-S','UDS','A2744'),('GOODS-N','EGS','NEP'); NM=10000
def blocks(d,am=2.): return pd.factorize(d.field.astype(str)+'_'+np.floor(d.dec*60/am).astype(int).astype(str)+'_'+np.floor(d.ra*np.cos(np.radians(d.dec.round(0)))*60/am).astype(int).astype(str))[0]
def frac(s,bl,nb=4000,seed=1):
    n=len(s)
    if n==0: return None
    k=bl.max()+1; a=np.bincount(bl,s>0,k).astype(float); c=np.bincount(bl,minlength=k).astype(float); w=np.random.default_rng(seed).multinomial((c>0).sum(),(c>0)/(c>0).sum(),size=nb); q=(w@a)/np.maximum(w@c,1); cw=int((s>0).sum()); return dict(N=n,cw=cw,ccw=n-cw,f=cw/n,binom=.5/np.sqrt(n),boot=float(q.std()),p=float(stats.binomtest(cw,n).pvalue))
def joint(d,s,seed=2,nb=4000,dip=True):
    x=np.c_[np.ones(len(d)),X(d.ra.values,d.dec.values)]; H=x.T@x; P=np.linalg.inv(H); b=P@(x.T@s)/2; rg=np.random.default_rng(seed); mk=np.empty((NM,4))
    for i in range(0,NM,500): mk[i:i+500]=(rg.integers(0,2,(500,len(s)),dtype=np.int8)*2.-1)@x@P.T/2
    bl=blocks(d); k=bl.max()+1; Hb=np.zeros((k,4,4)); Gb=np.zeros((k,4)); np.add.at(Hb,bl,x[:,:,None]*x[:,None,:]); np.add.at(Gb,bl,x*s[:,None]); fb=pd.Series(d.field.values).groupby(bl).first().values; W=np.zeros((nb,k))
    for f in np.unique(fb): j=np.where(fb==f)[0]; W[:,j]=rg.multinomial(len(j),np.ones(len(j))/len(j),size=nb)        # resample blocks inside each field
    B=np.linalg.solve(np.einsum('bk,kij->bij',W,Hb)+1e-6*np.eye(4),np.einsum('bk,ki->bi',W,Gb)[...,None])[...,0]/2; C=np.cov(B.T); C0=P/4; A=np.linalg.norm(b[1:]); Am=np.linalg.norm(mk[:,1:],axis=1); c2=lambda v: np.einsum('ni,ij,nj->n',v,np.linalg.inv(C0[1:,1:]),v); e=np.r_[1,GS]; E=float(e@b); sE=float(np.sqrt(max(e@C@e,e@C0@e))); r,dc=radec(b[1:]); l,bb=gal(r,dc); infl=max(1,np.trace(C[1:,1:])/np.trace(C0[1:,1:]))
    return dict(N=len(s),M=float(b[0]),sM=float(np.sqrt(max(C[0,0],C0[0,0]))),pM=float((np.abs(mk[:,0])>=abs(b[0])).mean()),A=float(A),A_noise=float(np.median(Am)),pA=float((1+(Am>=A).sum())/(NM+1)),pchi=float((1+(c2(mk[:,1:])>=c2(b[None,1:])[0]).sum())/(NM+1)),sA=float(np.sqrt(max(b[1:]@C[1:,1:]@b[1:],b[1:]@C0[1:,1:]@b[1:]))/A),l=float(l),b=float(bb),A95=float(upper(b[1:],C0[1:,1:]*infl,Amax=1.)),E=E,sE=sE,pE=float((np.abs(mk@e)>=abs(E)).mean()),E95=[E-1.96*sE,E+1.96*sE],excl10=(.10-E)/sE,alongGS=float(b[1:]@GS),salongGS=float(np.sqrt(max(GS@C[1:,1:]@GS,GS@C0[1:,1:]@GS))),infl=float(infl))
def everything(d,s,out):
    pub=pd.read_parquet(D('cat','published.parquet')); pub=pub[pub.n<=263]; d=d.assign(onlist=(cKDTree(X(pub.ra.values,pub.dec.values)).query(X(d.ra.values,d.dec.values))[0]<np.radians(.6/3600))&(d.field=='GOODS-S')); bl=blocks(d); show=lambda n,o: print(f"{n:26s} N={o['N']:5d} CW={o['cw']:5d} CCW={o['ccw']:5d}  CW share {100*o['f']:.1f} ± {100*max(o['boot'],o['binom']):.1f}%  p={o['p']:.3f}") if o else print(n,'none')
    print('== CW share by field'); out['field']={}
    for f in ORDER: k=(d.field==f).values; out['field'][f]=frac(s[k],bl[k]); show(f,out['field'][f])
    for n,k in (('GOODS-S on published list',d.onlist.values),('GOODS-S NOT on list',((d.field=='GOODS-S')&~d.onlist).values),('South (GS,UDS,A2744) off-list',(d.field.isin(SOUTH)&~d.onlist).values),('North (GN,EGS,NEP)',d.field.isin(NORTH).values),('all off-list',~d.onlist.values),('all',np.ones(len(d),bool)),('all z>1',(d.z>1).values)): out['field'][n]=frac(s[k],bl[k]); show(n,out['field'][n])
    S_,N_=out['field']['South (GS,UDS,A2744) off-list'],out['field']['North (GN,EGS,NEP)']; df=S_['f']-N_['f']; se=np.hypot(max(S_['boot'],S_['binom']),max(N_['boot'],N_['binom'])); out['south_minus_north']=[df,se]; print(f'South - North = {100*df:+.1f} ± {100*se:.1f} points')
    def sj(n,k): o=joint(d[k],s[k]); print(f"{n:22s} N={o['N']:5d} M={o['M']:+.4f}±{o['sM']:.4f} (p={o['pM']:.3f}) A={o['A']:.4f}±{o['sA']:.4f} noise~{o['A_noise']:.4f} p={o['pA']:.3f} A95={o['A95']:.3f} (l,b)=({o['l']:.0f},{o['b']:.0f}) | E={o['E']:+.4f}±{o['sE']:.4f} p={o['pE']:.3f} 0.10 excluded at {o['excl10']:.1f} sigma"); return o
    print('== Joint monopole+dipole; E = excess predicted toward GOODS-S'); out['joint']={}; off=~d.onlist.values
    out['joint']['PRIMARY off-list']=sj('PRIMARY off-list',off); out['joint']['all']=sj('all',np.ones(len(d),bool))
    for a,b in ZB:
        k=off&(d.z>a).values&(d.z<=b).values
        if k.sum()>40: out['joint'][f'z{a}-{b}']=sj(f'z {a}-{b} off-list',k)
    out['joint']['z>1']=sj('z>1 off-list',off&(d.z>1).values)
    e=out['joint']['PRIMARY off-list']; v='REPLICATES' if (e['E']>0 and e['pE']<.0027 and abs(e['E']-.1)<2*e['sE']) else 'COLLAPSES' if (e['excl10']>3 and abs(e['E'])<2*e['sE']) else 'INCONCLUSIVE'; out['verdict']=v; print('VERDICT by the frozen rule:',v); return d
if __name__=='__main__':
    d=table(); fake=len(sys.argv)>1 and sys.argv[1]=='fake'
    if not fake:
        g=json.load(open(R('gate.json'))); y=json.load(open(R('eyecheck.json'))); assert g['xband']>=.97 and min(g['mirror_null'])>.01 and g['sys_ok'] and y['agree']/y['judged']>=.9 and y['judged']/y['shown']>=.6 and os.path.exists(R('GATE_PASSED')),'gate not passed'
    e=d[label(d)].reset_index(drop=True); s=np.where(e.q>.5,1.,-1.)
    if fake: M,A=map(float,sys.argv[2:4]); s=np.where(np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 5).random(len(e))<.5+M+A*(X(e.ra.values,e.dec.values)@GS),1.,-1.)
    out={}; e=everything(e,s,out); json.dump(out,open(D('fake.json') if fake else R('results.json'),'w'),indent=1)
    if not fake:
        L0=lambda x,**k: label(d,x,each=0,peach=0)
        for nm,k in (('original frozen cut',L0(TAU)),('original, tau 0.3',L0(.3)),('original, tau 0.45',L0(.45)),('each band over 0.4',label(d,each=.4,peach=0)),('even stricter 0.475',label(d,each=.475,peach=.6))): q=d[k].reset_index(drop=True); t=np.where(q.q>.5,1.,-1.); o=joint(q,t); out.setdefault('robust',{})[nm]=o; gs=(q.field=='GOODS-S').values; print(f"ROBUST {nm}: GOODS-S {100*(t[gs]>0).mean():.1f}% of {gs.sum()} | N={o['N']} CW {100*(t>0).mean():.1f}% M={o['M']:+.4f} A={o['A']:.4f} p={o['pA']:.3f} E={o['E']:+.4f}±{o['sE']:.4f}")
        json.dump(out,open(R('results.json'),'w'),indent=1); e[['field','mosaic','ra','dec','z','z_kind','mag_auto','r50','onlist']].assign(spin=s.astype(int),q=e.q.round(4)).to_csv(R('jwst_spin_labels.csv'),index=False,float_format='%.6f')
