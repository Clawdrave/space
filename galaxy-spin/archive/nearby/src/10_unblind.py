"""UNBLINDING. Refuses to run unless results/gate.json says pass and the plan hash is unchanged."""
import json, hashlib, sys, numpy as np, pandas as pd
from common import *; from dipole import *; from sample import *; from conditions import attach
from scipy import stats
assert json.load(open(R('gate.json')))['pass'], 'null gate has not passed'
assert hashlib.sha256(open(os.path.join(ROOT,'PREREGISTRATION.md'),'rb').read()).hexdigest()==open(R('prereg.sha256')).read().split()[0], 'plan changed'
rows=[]; AX={'CMB kinematic dipole':(264,48),'CMB quad-octupole':(250,60),'North Galactic pole':(0,90),'Longo 2011':(52,68.5),'Shamir 2022 DESI':gal(63,-39),'Shamir 2021 DECaLS':gal(57,-10),'Shamir/Iye SDSS 2022':gal(165,40)}
def run(name,group,ra,dec,s,**k):
    o=analyse(np.asarray(ra,float),np.asarray(dec,float),np.asarray(s,float),**k); o.update(name=name,group=group); rows.append(o)
    print(f"{name:44s} N={o['N']:7d} CW%={100*o['ncw']/o['N']:.2f} m={o['m']:+.4f}±{o['sm']:.4f} A={o['A']:.4f} ±{o['sA']:.4f}(stat) ±{o['sjk']:.4f}(jk) ±{o['sbs']:.4f}(bs) null~{o['A_null']:.4f} p={o['pA']:.4f} pchi={o['pchi']:.4f} (l,b)=({o['l']:.0f},{o['b']:.0f})±{o['axis68']:.0f} A<{o['A95']:.4f}",flush=True); return o
d0=load(); lab=label(d0); d=attach(d0[lab!=0].assign(s=lab[lab!=0])); d['M']=absmag(d); d.to_parquet(R('labelled_spirals.parquet'))
P=run('PRIMARY (tau=0.4, nside=16)','primary',d.ra,d.dec,d.s)
for nm,kw in {'nside=32':dict(nside=32),'nside=8':dict(nside=8),'equal-area-leaning weights':dict(sc=.05)}.items(): run(nm,'robustness',d.ra,d.dec,d.s,**kw)
for tau in (.3,.45): s=label(d0,tau); run(f'tau={tau}','robustness',d0.ra[s!=0],d0.dec[s!=0],s[s!=0])
for a,b in ((0,.05),(.05,.1),(.1,.2),(.2,9)): x=d[(d.z>a)&(d.z<=b)]; run(f'z {a}-{b}' if b<9 else 'z > 0.20','redshift',x.ra,x.dec,x.s)
V=d[(d.z>.02)&(d.z<.15)&(d.M<-21.3)]; run('volume-limited 0.02<z<0.15, M_r<-21.3','volume',V.ra,V.dec,V.s); print('   volume-limited r-mag 95th pct',V.mag_r_desi.quantile(.95).round(2))
for g,x in d.groupby('region'): run(g,'region',x.ra,x.dec,x.s)
run('|b|>40','region',*[d[d.absb>40][c] for c in ('ra','dec','s')]); run('large galaxies r50>3.5"','region',*[d[d.est_petro_th50>3.5][c] for c in ('ra','dec','s')])
# independent catalogs
from astropy.io import fits
h=fits.open(D('jia2023','pre_desi.fits'),memmap=True)[1].data; cw,ac=np.array(h['P_CW'],float),np.array(h['P_ACW'],float); jr,jd=np.array(h['RA'],float),np.array(h['DEC'],float); js=np.where(cw>.7,1,np.where(ac>.7,-1,0)); jz=np.array(h['Z_SPEC'],float)
J=js!=0; run('Jia+2023 CE-ResNet, Legacy images','replication',jr[J],jd[J],js[J])
G=pd.read_csv(D('jia2023','reduced_gz1.csv'))
for nm,c in (('Jia+2023 CE-ResNet, SDSS images','sdss'),('Galaxy Zoo 1 human votes, SDSS','gz')): s=np.where(G['p_cw_'+c]>.7,1,np.where(G['p_acw_'+c]>.7,-1,0)); run(nm,'replication',G.ra[s!=0],G.dec[s!=0],s[s!=0])
# fixed axes, 1 dof
print('\nfixed-axis projections (A along axis, sigma uses jackknife-inflated error)'); f=Fit(d.ra.values,d.dec.values,16); r=f.solve(d.s.values.astype(float)); cj=f.resample(d.s.values.astype(float))[0][1:,1:]; fx=[]
for n,(l,b) in AX.items():
    u=vec(*eq(l,b)); se=max(np.sqrt(u@f.cov[1:,1:]@u),np.sqrt(u@cj@u)); a=r['v']@u; fx.append(dict(axis=n,l=float(l),b=float(b),A=float(a),se=float(se),z=float(a/se),sep=float(np.degrees(np.arccos(abs(u@r['v'])/r['A']))))); print(f"  {n:24s} ({l:.0f},{b:.0f})  A={a:+.4f}±{se:.4f}  {a/se:+.2f} sigma")
# JADES field neighbourhood: 105 CCW / 158 CW claimed at RA 53.1 Dec -27.8
c=vec(53.1,-27.8); q=vec(d.ra.values,d.dec.values)@c; loc=[]; print('\nlow-z spirals around the JADES GOODS-S field')
for R_ in (5,10,20): k=q>np.cos(np.radians(R_)); n=int(k.sum()); p=(d.s[k]>0).mean(); loc.append(dict(radius=R_,n=n,cw=float(p),se=float(.5/n**.5))); print(f'  within {R_:2d} deg: N={n}, CW fraction {p:.4f}±{.5/n**.5:.4f}; JADES 0.601±0.030 differs by {(.6008-p)/np.hypot(.0302,.5/n**.5):.1f} sigma (both errors)')
# the older papers' choice: fit a dipole WITHOUT a free uniform (monopole) term
print('\ndipole-only fits (monopole forced to zero) versus joint fit'); mono=[]
import common
for nm,ra,dec,s in (('Galaxy Zoo 1 human votes',*[G[c][(G.p_cw_gz>.7)|(G.p_acw_gz>.7)] for c in ('ra','dec')],np.where(G.p_cw_gz>.7,1,-1)[(G.p_cw_gz>.7)|(G.p_acw_gz>.7)]),('Jia CNN on the same SDSS images',*[G[c][(G.p_cw_sdss>.7)|(G.p_acw_sdss>.7)] for c in ('ra','dec')],np.where(G.p_cw_sdss>.7,1,-1)[(G.p_cw_sdss>.7)|(G.p_acw_sdss>.7)]),('This work, full sky',d.ra,d.dec,d.s.values)):
    s=np.asarray(s,float); ra,dec=np.asarray(ra,float),np.asarray(dec,float)
    if common.FAKE: s=s*np.random.default_rng(1).choice([-1.,1.],len(s))
    a=Fit(ra,dec,16,mono=False).solve(s); b=Fit(ra,dec,16).solve(s); f1=(s>0).mean(); pa,pb=stats.chi2.sf(a['chi2'],3),stats.chi2.sf(b['chi2'],3); rr,dd=radec(a['v']); ll,bb=gal(rr,dd)
    mono.append(dict(name=nm,N=len(s),cw=float(f1),z_mono=float((f1-.5)*2*len(s)**.5),A_only=a['A'],sig_only=float(sig(pa)),l=float(ll),b=float(bb),A_joint=b['A'],sig_joint=float(sig(pb)))); q=mono[-1]
    print(f"  {nm:34s} N={len(s)} CW {100*f1:.2f}% ({q['z_mono']:+.1f} sigma)  dipole-only A={a['A']:.4f} {q['sig_only']:.1f} sigma toward (l,b)=({ll:.0f},{bb:.0f})  |  joint A={b['A']:.4f} {q['sig_joint']:.1f} sigma")
# detection power of the primary test for a real dipole of amplitude A in a random direction
rg=np.random.default_rng(77); X=f.X[:,1:]; null=np.sort(np.linalg.norm(f.mocks(20000,78)[:,1:],axis=1)); cut=np.quantile(null,1-.0027); pw={}
for A in (.004,.006,.008,.01,.012,.015,.02):
    u=rg.normal(size=(3000,3)); u/=np.linalg.norm(u,axis=1)[:,None]; y=2*rg.binomial(f.N.astype(int),np.clip(.5+A*(u@X.T),0,1))/f.N-1; pw[A]=float((np.linalg.norm(((y@f.P.T)/2)[:,1:],axis=1)>cut).mean())
print('power to detect at 3 sigma:',{k:round(v,3) for k,v in pw.items()})
json.dump(dict(rows=rows,fixed=fx,jades=loc,mono=mono,power={str(k):v for k,v in pw.items()}),open(R('results.json'),'w'),default=float,indent=1)
pd.DataFrame(rows).drop(columns='v').to_csv(R('dipole_table.csv'),index=False)
