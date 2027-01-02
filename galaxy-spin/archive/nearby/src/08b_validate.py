"""Label quality on galaxies the scoring model never trained on. Prints agreement only (sign-symmetric, sky-blind)."""
import numpy as np, pandas as pd, json
from scipy.spatial import cKDTree
from astropy.io import fits
from common import *; from sample import *; from dipole import vec
d=load(); s=label(d); k=s!=0; print(f'candidates {len(d)}, accepted {k.sum()} ({k.mean():.3f}); north(dec>32.4) {(k&(d.dec>32.375)).sum()}, dec<0 {(k&(d.dec<0)).sum()}, dec<-20 {(k&(d.dec<-20)).sum()}, with z {(k&d.z.notna()).sum()}')
x=d[k].assign(s=s[k]); out=dict(cand=len(d),acc=int(k.sum()))
def rep(n,a,b,extra=''):
    ok=(a!=0)&(b!=0); ag=(a[ok]==b[ok]).mean(); N=ok.sum(); print(f'{n:58s} agree {ag:.5f}  ({N-int(round(ag*N))} disagreements in {N}){extra}'); out[n]=(float(ag),int(N)); return ag
h=fits.open(D('jia2023','pre_desi.fits'),memmap=True)[1].data; J=pd.DataFrame({c:np.array(h[c],float) for c in ('P_CW','P_ACW','RA','DEC')}); tr=cKDTree(vec(J.RA,J.DEC)); dd,ix=tr.query(vec(x.ra,x.dec)); m=dd<np.radians(1.5/3600)
js=np.where(J.P_CW>.7,1,np.where(J.P_ACW>.7,-1,0))[ix]; js=np.where(m,js,0); rep('vs Jia CE-ResNet on Legacy images (p>0.7)',x.s.values,js); js5=np.where(m,np.where(J.P_CW>J.P_ACW,1,-1)[ix],0); rep('vs Jia CE-ResNet, any probability',x.s.values,js5)
for lo,hi in ((0,16.5),(16.5,17.5),(17.5,18.2),(18.2,19)): q=((x.mag_r_desi>lo)&(x.mag_r_desi<=hi)).values; rep(f'   any probability, r {lo}-{hi}',x.s.values[q],js5[q])
g=pd.read_csv(D('jia2023','reduced_gz1.csv')); i=x.gz1_row.values; o=i>=0; G=g.iloc[np.where(o,i,0)]
rep('vs Jia CE-ResNet on SDSS images (p>0.7)',x.s.values,np.where(o,np.where(G.p_cw_sdss>.7,1,np.where(G.p_acw_sdss>.7,-1,0)),0)); rep('vs Galaxy Zoo 1 human majority (>0.8)',x.s.values,np.where(o,np.where(G.p_cw_gz>.8,1,np.where(G.p_acw_gz>.8,-1,0)),0)); rep('vs Galaxy Zoo 1 human majority (any)',x.s.values,np.where(o,np.sign(G.p_cw_gz-G.p_acw_gz),0).astype(int))
# internal: two halves (image vs mirror at independent angles) disagree on direction, before the consistency cut
q=d.cw/(d.cw+d.ccw); qf=1-d.fcw/(d.fcw+d.fccw); c=((q-.5).abs()>.4)&((d.cw+d.ccw)>.5)
for n,r in (('dec>32.4 BASS/MzLS',d.dec>32.375),('dec 0..32 DECam',(d.dec>0)&(d.dec<32.375)),('dec -20..0 DECam',(d.dec<0)&(d.dec>-20)),('dec<-20 DECam',d.dec<-20)): print(f'   {n:22s} accepted {k[r.values].mean():.3f}; image-confident but mirror disagrees on direction {((qf[c&r]-.5)*(q[c&r]-.5)<0).mean():.5f}')
json.dump(out,open(R('validation.json'),'w'),indent=1)
