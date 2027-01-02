"""Two things seen in 19: low p in two spec/photo sub-bins, and fewer detections when planting in the real labels. Are they expected?"""
import json, sys, numpy as np, pandas as pd
from common import *; from dipole import *
d=pd.read_parquet(R('labelled_spirals.parquet')); s=d.s.values.astype(float); ra,dec=d.ra.values,d.dec.values; part=sys.argv[1]; out={}
B=((0,.05),(.05,.1),(.1,.2),(.2,9)); sp=(d.spec_z.notna()&(d.spec_z>0)).values; ph=~sp&(d.photo_z>0).values
if part=='global':
    d['abs']=d.b.abs(); S={f'z{a}-{b}':((d.z>a)&(d.z<=b)).values for a,b in B}; S['volume']=((d.z>.02)&(d.z<.15)&(d.M<-21.3)).values; S.update({g:(d.region==g).values for g in d.region.unique()}); S['|b|>40']=(d['abs']>40).values; S['large']=(d.est_petro_th50>3.5).values; S['all']=np.ones(len(d),bool)
    for nm,m,z in (('spec',sp,d.spec_z),('photo',ph,d.photo_z)):
        for a,b in ((0,9),)+B: S[f'{nm} {a}-{b}']=m&((z>a)&(z<=b)).values
    Ft={k:Fit(ra[m],dec[m],16) for k,m in S.items()}; I={k:np.where(m)[0] for k,m in S.items()}; rg=np.random.default_rng(41); n=1500; T=np.empty((n+1,len(S))); V={}
    for i in range(n+1):
        q=s if i==0 else rg.choice(np.array([-1.,1.]),len(s))
        for j,k in enumerate(S):
            f=Ft[k]; v=((f.P@(np.bincount(f.ix,q[I[k]],minlength=len(f.N))/f.N))/2)[1:]; T[i,j]=np.linalg.norm(v)
            if i==0: V[k]=v
    p=np.array([[(T[1:,j]>=T[i,j]).mean() for j in range(len(S))] for i in range(n+1)]); mp=p.min(1); g=float((mp[1:]<=mp[0]).mean()); k0=list(S)[int(p[0].argmin())]
    print(f'{len(S)} looks: smallest p={mp[0]:.4f} ({k0}); coin-toss skies with a smallest p at least this low: {100*g:.0f}%; looks below 0.05: {(p[0]<.05).sum()}, coin-toss skies with as many: {100*((p[1:]<.05).sum(1)>=(p[0]<.05).sum()).mean():.0f}%')
    L=['spec 0-0.05','photo 0-0.05','spec 0.05-0.1','photo 0.05-0.1']; ang=lambda a,b: float(np.degrees(np.arccos(V[a]@V[b]/np.linalg.norm(V[a])/np.linalg.norm(V[b]))))
    for a,b in ((0,1),(2,3),(0,2),(1,2)): print(f'  angle between axes of {L[a]} and {L[b]}: {ang(L[a],L[b]):.0f} deg')
    for a,b in (('spec','photo'),):
        for z in ('0-0.05','0.05-0.1'):
            f1,f2=Ft[f'spec {z}'],Ft[f'photo {z}']; dv=V[f'spec {z}']-V[f'photo {z}']; C=f1.cov[1:,1:]+f2.cov[1:,1:]; from scipy.stats import chi2; x=float(dv@np.linalg.solve(C,dv)); print(f'  spec vs photo dipole at z {z}: chi2={x:.1f}/3, p={chi2.sf(x,3):.3f}')
    out=dict(looks=len(S),p=dict(zip(S,map(float,p[0]))),global_p=g,n_below_05=int((p[0]<.05).sum()),frac_as_many=float(((p[1:]<.05).sum(1)>=(p[0]<.05).sum()).mean()))
else:
    f=Fit(ra,dec,16); null=np.linalg.norm(f.mocks(20000,21)[:,1:],axis=1); cut=np.quantile(null,1-.0027); rg=np.random.default_rng(51); print('3-sigma cut on A:',round(float(cut),4)); X=f.X[:,1:]; n=f.N.astype(int); P=f.P
    def inject(k,A,u):   # k = CW count per pixel; mirror galaxies so that P(CW) moves by A cos(theta)
        t=A*(X@u); up=rg.binomial(n-k,np.clip(2*t,0,1)); dn=rg.binomial(k,np.clip(-2*t,0,1)); return np.linalg.norm(((P@(2*(k+up-dn)/n-1))/2)[1:])
    def rate(k,m): 
        r=0
        for _ in range(m): u=rg.normal(size=3); r+=inject(k,.01,u/np.linalg.norm(u))>cut
        return r/m
    kr=np.round((np.bincount(f.ix,s,minlength=len(n))+n)/2).astype(int); real=rate(kr,6000); Aq=[];Rq=[]
    for _ in range(600): k=rg.binomial(n,.5); Aq.append(np.linalg.norm(((P@(2*k/n-1))/2)[1:])); Rq.append(rate(k,60))
    Aq,Rq=map(np.array,(Aq,Rq)); lo=Aq<np.quantile(Aq,.1); print(f'A=0.01 planted, found at 3 sigma: real labels {100*real:.1f}% (6000 axes); all coin-toss skies {100*Rq.mean():.1f}%; the 10% quietest coin-toss skies {100*Rq[lo].mean():.1f}%; the 10% noisiest {100*Rq[Aq>np.quantile(Aq,.9)].mean():.1f}%'); out=dict(cut=float(cut),real=real,coin=float(Rq.mean()),quiet=float(Rq[lo].mean()),noisy=float(Rq[Aq>np.quantile(Aq,.9)].mean()))
json.dump(out,open(R(f'followup_{part}.json'),'w'),indent=1)
