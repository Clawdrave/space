"""Independent checks of the headline number: no HEALPix, no weights, different code path."""
import json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy import stats
from common import *; from dipole import vec, gal, radec, Fit, analyse
d=pd.read_parquet(R('labelled_spirals.parquet')); s=d.s.values.astype(float); n=vec(d.ra.values,d.dec.values); X=np.c_[np.ones(len(s)),n]; out={}
def newton(X):
    p=np.zeros(X.shape[1])
    for _ in range(30):
        w=s/(.5+s*(X@p)); step=np.linalg.solve((X*(w**2)[:,None]).T@X,X.T@w); p=p+step
        if np.abs(step).max()<1e-12: break
    assert ((.5+s*(X@p))>0).all(); return p,np.log(.5+s*(X@p)).sum()
p4,L4=newton(X); p1,L1=newton(X[:,:1]); class_=type('r',(),{}); r=class_(); r.x=p4; v=p4[1:]; lr=2*(L4-L1)
print(f'per-galaxy maximum likelihood: m={r.x[0]:+.5f} A={np.linalg.norm(v):.5f} LR chi2(3)={lr:.2f} p={stats.chi2.sf(lr,3):.3f}'); out['ml']=dict(m=r.x[0],A=float(np.linalg.norm(v)),p=float(stats.chi2.sf(lr,3)))
f=Fit(d.ra.values,d.dec.values,16); b=f.solve(s); print('HEALPix fit vector',np.round(b['v'],5),' ML vector',np.round(v,5))
# inject a real dipole into the REAL labels by mirroring galaxies with position-dependent probability (mirroring flips the label in 46447/46447 tests)
rg=np.random.default_rng(4); null=np.sort(np.linalg.norm(f.mocks(10000,9)[:,1:],axis=1)); out['inject']=[]
for A,(ra,dec) in ((.01,(63,-39)),(.02,(63,-39)),(.1,(53.1,-27.8))):
    u=vec(ra,dec); R_=[]
    for i in range(40): t=A*(n@u); pf=np.where(s*np.sign(t)<0,2*np.abs(t),0); q=np.where(rg.random(len(s))<pf,-s,s); w=f.solve(q); R_.append([w['A'],w['v']@u,(null>=w['A']).mean()])
    R_=np.array(R_); print(f'inject A={A} into real labels: recovered |A|={R_[:,0].mean():.4f}, along axis {R_[:,1].mean():.4f}, 3-sigma detections {(R_[:,2]<.0027).mean():.2f}'); out['inject'].append([A,*R_.mean(0)])
t=cKDTree(n); pr=t.query_pairs(np.radians(10/3600),output_type='ndarray'); print('accepted pairs within 10 arcsec (possible duplicates):',len(pr),' same label:',int((s[pr[:,0]]==s[pr[:,1]]).sum())); keep=np.ones(len(s),bool); keep[pr[:,1]]=False; o=analyse(d.ra.values[keep],d.dec.values[keep],s[keep]); print(f"without them: N={o['N']} A={o['A']:.5f} p={o['pA']:.3f} A95={o['A95']:.4f}"); out['dedup']=dict(n=len(pr),A=o['A'],p=o['pA'],A95=o['A95'])
sh=dict(south=(229900,228461),north=(411808,416925)); print('hemispheres, CW fraction (Shamir 2022 DESI counts vs this work)')
for k,m in (('south',d.dec.values<0),('north',d.dec.values>=0)): a,c=sh[k]; N=m.sum(); p=(s[m]>0).mean(); print(f'  {k}: Shamir {a/(a+c):.4f}±{.5/(a+c)**.5:.4f} | here {p:.4f}±{.5/N**.5:.4f} (N={N})'); out[k]=[a/(a+c),.5/(a+c)**.5,float(p),float(.5/N**.5),int(N)]
for z0,z1 in ((0,.05),(.05,.1),(.1,.2),(.2,9)): x=(d.z>z0)&(d.z<=z1); w=Fit(d.ra.values[x],d.dec.values[x],16).solve(s[x]); print(f'  z {z0}-{z1} dipole vector',np.round(w['v'],4))
print('median z',d.z.median().round(3),' 5-95%',d.z.quantile([.05,.95]).round(3).tolist()); out['z']=[float(d.z.median()),*d.z.quantile([.05,.95]).tolist()]
gz=pd.DataFrame(json.load(open(R('results.json')))['mono']).iloc[0]; L=vec(52,68.5); q=-vec(gz.l,gz.b); print('GZ1 human dipole-only axis (S-excess end flipped) vs Longo axis: angle',np.degrees(np.arccos(q@L)).round(1)); out['gz_longo_angle']=float(np.degrees(np.arccos(q@L)))
json.dump(out,open(R('verify.json'),'w'),default=float,indent=1)
