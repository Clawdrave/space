"""Additions requested after unblinding: spec-z and photo-z kept apart, planted dipoles 0.01/0.03, joint look-elsewhere correction, Longo at his own depth."""
import json, sys, numpy as np, pandas as pd
from common import *; from dipole import *
d=pd.read_parquet(R('labelled_spirals.parquet')); s=d.s.values.astype(float); ra,dec=d.ra.values,d.dec.values; part=sys.argv[1]; out={}
B=((0,.05),(.05,.1),(.1,.2),(.2,9))
if part=='z':
    sp=d.spec_z.notna()&(d.spec_z>0); ph=~sp&(d.photo_z>0); rows=[]
    for nm,m,z in (('spectroscopic',sp,d.spec_z),('photometric',ph,d.photo_z)):
        for a,b in ((0,9),)+B:
            k=(m&(z>a)&(z<=b)).values; o=analyse(ra[k],dec[k],s[k]); o.pop('v'); o.update(kind=nm,zlo=a,zhi=b,south=float((dec[k]<0).mean())); rows.append(o); print(f"{nm:14s} z {a}-{b if b<9 else 'max'}: N={o['N']:6d} south={o['south']:.2f} A={o['A']:.4f}±{o['sjk']:.4f} noise~{o['A_null']:.4f} p={o['pA']:.3f} A95={o['A95']:.4f}",flush=True)
    b=d[sp&(d.photo_z>0)]; dz=(b.photo_z-b.spec_z)/(1+b.spec_z); print('photo-z check on spirals with both: N',len(b),'median offset',round(float(dz.median()),4),'scatter(1.48MAD)',round(float(1.4826*(dz-dz.median()).abs().median()),4),'outliers>0.05',round(float((dz.abs()>.05).mean()),4)); out=dict(rows=rows,photoz=dict(n=len(b),off=float(dz.median()),sc=float(1.4826*(dz-dz.median()).abs().median()),out=float((dz.abs()>.05).mean())))
if part=='inject':
    f=Fit(ra,dec,16); null=np.sort(np.linalg.norm(f.mocks(20000,21)[:,1:],axis=1)); cut=np.quantile(null,1-.0027); rg=np.random.default_rng(22); X=f.X[:,1:]; N=f.N.astype(int)
    for A in (0,.01,.02,.03):
        u=rg.normal(size=(4000,3)); u/=np.linalg.norm(u,axis=1)[:,None]; y=2*rg.binomial(N,.5+A*(u@X.T))/f.N-1; v=((y@f.P.T)/2)[:,1:]; a=np.linalg.norm(v,axis=1); al=(v*u).sum(1); ang=np.degrees(np.arccos(al/a)); out[A]=dict(along=float(al.mean()),sd=float(al.std()),A_med=float(np.median(a)),axis_err=float(np.median(ang)),det3=float((a>cut).mean())); print(f'planted A={A}: recovered along axis {al.mean():.4f}±{al.std():.4f} per trial, median axis error {np.median(ang):.0f} deg, found at 3 sigma in {100*(a>cut).mean():.1f}% of trials')
    # same, planted in the real labels by mirroring galaxies, random axes
    for A in (.01,.03):
        r=[]
        for i in range(60): w=rg.normal(size=3); w/=np.linalg.norm(w); t=A*(vec(ra,dec)@w); q=np.where((s*np.sign(t)<0)&(rg.random(len(s))<2*np.abs(t)),-s,s); k=f.solve(q); r.append([k['v']@w,k['A']>cut])
        r=np.array(r,float); out[f'real_{A}']=dict(along=float(r[:,0].mean()),det=float(r[:,1].mean())); print(f'  planted in the REAL labels, A={A}: along axis {r[:,0].mean():.4f}, found {100*r[:,1].mean():.0f}%')
if part=='looks':
    d['abs']=d.b.abs(); S={f'z{a}-{b}':((d.z>a)&(d.z<=b)).values for a,b in B}; S['volume']=((d.z>.02)&(d.z<.15)&(d.M<-21.3)).values; S.update({g:(d.region==g).values for g in d.region.unique()}); S['|b|>40']=(d['abs']>40).values; S['large']=(d.est_petro_th50>3.5).values; S['all']=np.ones(len(d),bool)
    F_={k:Fit(ra[m],dec[m],16) for k,m in S.items()}; I={k:np.where(m)[0] for k,m in S.items()}; rg=np.random.default_rng(31); n=1200; T=np.empty((n+1,len(S)))
    for i in range(n+1):
        q=s if i==0 else rg.choice(np.array([-1.,1.]),len(s))
        for j,k in enumerate(S): f=F_[k]; T[i,j]=np.linalg.norm(((f.P@(np.bincount(f.ix,q[I[k]])/f.N))/2)[1:])
    p=np.array([[(T[1:,j]>=T[i,j]).mean() for j in range(len(S))] for i in range(n+1)]); mp=p.min(1); g=(mp[1:]<=mp[0]).mean(); print({k:round(x,3) for k,x in zip(S,p[0])}); print(f'{len(S)} looks: smallest p = {mp[0]:.3f} ({list(S)[p[0].argmin()]}); random skies with a smallest p at least this low: {100*g:.0f}%'); out=dict(p={k:float(x) for k,x in zip(S,p[0])},global_p=float(g))
if part=='axes':
    def proj(k,l,b): f=Fit(ra[k],dec[k],16); u=vec(*eq(l,b)); r=f.solve(s[k]); c=f.resample(s[k])[0][1:,1:]; return float(r['v']@u),float(max(np.sqrt(u@f.cov[1:,1:]@u),np.sqrt(u@c@u)))
    al=np.ones(len(d),bool)
    for n_,k,l,b in (('Longo axis, z<0.085 (his range)',(d.z<.085).values&(d.z>0).values,52,68.5),('Longo axis, all',al,52,68.5),('Planck 2013 quadrupole axis',al,238.5,76.6),('Planck 2013 octupole axis',al,239.0,64.3),('CMB kinematic dipole',al,264.02,48.25)): a,e=proj(k,l,b); out[n_]=[a,e,int(k.sum())]; print(f'{n_}: N={k.sum()} A={a:+.4f}±{e:.4f} ({a/e:+.1f} sigma); |A|=0.0204 is {(.0204-abs(a))/e:.1f} sigma away')
json.dump(out,open(R(f'extra_{part}.json'),'w'),default=float,indent=1)
