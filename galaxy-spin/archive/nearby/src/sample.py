import pandas as pd, numpy as np
from common import *
def label(d,tau=.4,ps=.5,dis=.1):
    """symmetric acceptance; returns spin +1 CW / -1 CCW / 0 rejected"""
    q=d.cw/(d.cw+d.ccw); qf=d.fcw/(d.fcw+d.fccw); s=(d.cw+d.ccw+d.fcw+d.fccw)/2; qq=(q+1-qf)/2
    ok=(s>ps)&((qq-.5).abs()>tau)&((q-(1-qf)).abs()<dis)&((q-.5)*(.5-qf)>0); r=np.where(ok,np.where(qq>.5,1,-1),0); return r*np.random.default_rng(len(r)+int(tau*100)).choice([-1,1],len(r)) if FAKE else r
def load(mode='real'):
    d=pd.read_parquet(R(f'SEALED_scores_{mode}.parquet')).set_index('dr8_id'); t=pd.read_parquet(D('targets.parquet')).set_index('dr8_id')
    d=d.join(t[t.cand],how='inner'); z=d.redshift.where(d.spec_z.isna(),d.spec_z); d['z']=z.where(z>0); return d
def absmag(d):
    from astropy.cosmology import Planck18; z=d.z.clip(1e-4,2); g=np.linspace(0,2.01,4000)[1:]; return d.mag_r_desi-np.interp(z,g,Planck18.distmod(g).value)
