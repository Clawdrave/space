"""Merge sealed scores with the spin-blind catalogue, remove double detections, apply the label rule. load(blind=True) never returns a direction."""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from common import *
TAU,PSP,MIR=.4,.5,.1; ZB=((0,.5),(.5,1.5),(1.5,3.),(3.,20.)); ORDER=['GOODS-S','GOODS-N','EGS','COSMOS','UDS','A2744','NEP']
X=lambda r,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
SW={'f200w','F150W'}
def nep_z(C):
    """NEP has no redshift table: nearest neighbours in F090W..F444W colour and magnitude, trained on the other fields"""
    b=['f090w','f115w','f200w','f356w','f444w']; f=np.stack([C[k+'_flux_aper_1'].values for k in b],1); m=-2.5*np.log10(np.clip(f,1e-9,None)); g=(f>0).all(1); c=np.c_[np.diff(m,axis=1),.35*(m[:,3]-np.nanmedian(m[g,3]))]; tr=np.where(g&(C.z_phot>0)&(C.mag_auto<24.5))[0]; te=np.where(g&(C.mosaic=='nexus-nep-grizli-v7.4')&(C.mag_auto<24.5))[0]
    T=cKDTree(c[tr]); z=C.z_phot.values[tr]; _,i=T.query(c[tr],k=21); cv=np.median(z[i[:,1:]],1); s=(cv-z)/(1+z); _,j=T.query(c[te],k=20); return te,np.median(z[j],1),1.48*np.median(abs(s-np.median(s))),float((abs(s)>.15).mean())
def table():
    C=pd.read_parquet(D('cat','all.parquet')); te,z,sc,out=nep_z(C); C.loc[C.index[te],'z_phot']=z; C['z_kind']=np.where(C.z_spec>0,'spec',np.where(C.index.isin(C.index[te]),'colour','phot')); C['z']=np.where(C.z_spec>0,C.z_spec,C.z_phot)
    S={}
    for p in glob.glob(D('SEALED','*.parquet')):
        n=os.path.basename(p)[:-8]
        if n.startswith('PUB'): continue
        cw=n.startswith('CW-'); b=n[3:].split('_')[0] if cw else n.rsplit('-',1)[1]; t=pd.read_parquet(p); t=t[t.zf<.02]; S.setdefault((cw,'SW' if b in SW else 'LW'),[]).append(t.set_index('idx')[['cw','ccw','oth','mcw','mccw','moth']])
    def join(cw,cat):
        a,b=(pd.concat(S[(cw,k)]) if (cw,k) in S else pd.DataFrame(columns=['cw','ccw','oth','mcw','mccw','moth'],dtype=float) for k in ('SW','LW')); return cat.join(a.add_suffix('_S'),how='inner').join(b.add_suffix('_L'),how='inner')
    d=join(False,C); d['src']='DJA'
    if (True,'LW') in S and (True,'SW') in S:
        W=pd.read_parquet(D('cat','cosmosweb.parquet')).join(pd.read_parquet(D('cat','cosmosweb_shape.parquet'))); W['field'],W['mosaic'],W['z'],W['z_kind'],W['mag_auto']='COSMOS','cosmos-web',W.z_phot,'phot',W.uvista_ks_mag; w=join(True,W); w['src']='CW'; d=pd.concat([d,w],ignore_index=True)
    d=d.reset_index(drop=True); pr=d.src.eq('DJA').values*1e3-d.mag_auto.values; x=X(d.ra.values,d.dec.values); drop=np.zeros(len(d),bool)
    for i,j in cKDTree(x).query_pairs(np.radians(.4/3600)): drop[i if pr[i]<pr[j] else j]=True
    d=d[~drop]; l=(d.mosaic=='abell2744clu-grizli-v7.2')&(d.z>.4)&(np.hypot((d.ra-3.5862)*np.cos(np.radians(30.4)),d.dec+30.4001)*60<1.2); d=d[~l]   # strong-lensing core can mirror images
    for k in 'SL': d['q'+k]=d['cw_'+k]/(d['cw_'+k]+d['ccw_'+k]); d['qm'+k]=d['mcw_'+k]/(d['mcw_'+k]+d['mccw_'+k]); d['P'+k]=1-d['oth_'+k]
    d['q'],d['qm'],d['P']=(d.qS+d.qL)/2,(d.qmS+d.qmL)/2,(d.PS+d.PL)/2; d.attrs=dict(z_scatter=sc,z_out=out,dup=int(drop.sum()),lens=int(l.sum())); return d.reset_index(drop=True)
def label(d,tau=TAU,psp=PSP,each=.465,peach=.5):
    """each, peach: the tightening from the dated addendum (every band alone); each=peach=0 gives the cut frozen in the plan"""
    ok=((d.qS-.5).abs()>each)&((d.qL-.5).abs()>each)&(d.PS>peach)&(d.PL>peach)&((d.q-.5).abs()>tau)&(d.P>psp)&((d.qS>.5)==(d.qL>.5))&((d.q+d.qm-1).abs()<MIR); return ok
