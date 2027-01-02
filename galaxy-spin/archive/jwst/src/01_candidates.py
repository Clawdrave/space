"""Spin-blind candidate list for the DJA fields: bright, resolved, not edge-on. AB mags; DJA fluxes are in units given by the table (checked: mag_auto)."""
import glob, numpy as np, pandas as pd
from astropy.table import Table
from common import *
FI=[('GOODS-S','gds-grizli-v7.2'),('GOODS-N','gdn-grizli-v7.3'),('EGS','ceers-full-grizli-v7.4'),('COSMOS','primer-cosmos-east-grizli-v7.0'),('COSMOS','primer-cosmos-west-grizli-v7.0'),('UDS','primer-uds-north-grizli-v7.2'),('UDS','primer-uds-south-grizli-v7.2'),('A2744','abell2744clu-grizli-v7.2'),('NEP','nexus-nep-grizli-v7.4'),('NEP','spitzer_idf-grizli-v7.4')]
out=[]
for fld,m in FI:
    p=D('cat',m+'-fix_phot.fits'); p=p if os.path.exists(p) else D('cat',m+'_phot.fits'); t=Table.read(p); zp=D('cat',m+'.zout.fits'); zp=zp if os.path.exists(zp) else D('cat',m+'-fix.eazypy.zout.fits')
    c={k:np.asarray(t[k]) for k in ('id','ra','dec','x_image','y_image','a_image','b_image','flux_radius','mag_auto','flux_auto') if k in t.colnames}
    for b in ('f090w','f115w','f150w','f200w','f277w','f356w','f444w'):
        for s in ('flux_aper_1','fluxerr_aper_1'): k=f'{b}_{s}'; c[k]=np.asarray(t[k],float) if k in t.colnames else np.full(len(t),np.nan)
    d=pd.DataFrame({k:np.asarray(v).astype('f8') for k,v in c.items()}); d['field'],d['mosaic']=fld,m
    if os.path.exists(zp):
        z=Table.read(zp); zr,zd=np.asarray(z['ra'],float),np.asarray(z['dec'],float)   # always match on the sky: the GOODS-N redshift table uses different ids
        from scipy.spatial import cKDTree
        X=lambda r,e: np.c_[np.cos(np.radians(e))*np.cos(np.radians(r)),np.cos(np.radians(e))*np.sin(np.radians(r)),np.sin(np.radians(e))]
        s,i=cKDTree(X(zr,zd)).query(X(d.ra.values,d.dec.values)); ok=np.degrees(s)*3600<.2; g=lambda k: np.where(ok,np.asarray(z[k],float)[i],np.nan)
        d['z_phot']=g('z_phot'); d['z_spec']=g('z_spec'); d['mass']=g('mass') if 'mass' in z.colnames else np.nan; print('   redshift matched %.3f of bright sources'%ok[d.mag_auto.values<24.5].mean())
    print(m,len(t),'px scale',t.meta.get('PIXEL_SCALE',t.meta.get('ASEC_0')),'zout',os.path.exists(zp),'| mag_auto med %.1f  flux_radius(px) med %.1f'%(np.nanmedian(d.mag_auto),np.nanmedian(d.flux_radius)),'| bands',[b for b in ('f090w','f115w','f150w','f200w','f277w','f356w','f444w') if np.isfinite(d[b+'_flux_aper_1']).any()],flush=True); out.append(d)
d=pd.concat(out,ignore_index=True); d['r50']=d.flux_radius*.04; d['ba']=d.b_image/d.a_image; d.to_parquet(D('cat','all.parquet'))
for a in (23,24,24.5,25): print(a,d[(d.mag_auto<a)&(d.r50>.2)&(d.ba>.45)].groupby('field').size().to_dict())
q=d[(d.mag_auto<24.5)]; print(q.groupby('field').r50.describe()[['min','25%','50%','75%','max']]); print('z>1 share',(q.z_phot>1).mean())
