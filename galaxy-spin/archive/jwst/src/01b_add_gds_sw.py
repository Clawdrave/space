"""GOODS-S south-west corner (separate DJA mosaic). Appended after the other rows so earlier row numbers stay valid. Also rebuilds the published-galaxy position list (directions not read)."""
import io, tarfile, shutil, requests, numpy as np, pandas as pd
from astropy.table import Table; from scipy.spatial import cKDTree
from common import *
m='gds-sw-grizli-v7.0'; B='https://s3.amazonaws.com/grizli-v2/JwstMosaics/v7/'+m; UA={'User-Agent':'generic-python-client'}; A=pd.read_parquet(D('cat','all.parquet'))
if not (A.mosaic==m).any():
    a,b=D('cat','sw_phot.fits'),D('cat','sw_z.fits')
    with open(a,'wb') as f: shutil.copyfileobj(requests.get(B+'-fix_phot.fits',stream=True,timeout=60,headers=UA).raw,f,1<<20)
    with tarfile.open(fileobj=requests.get(B+'-fix.photoz.tar.gz',stream=True,timeout=60,headers=UA).raw,mode='r|gz') as t:
        for x in t:
            if x.isfile() and x.name.endswith('zout.fits'): shutil.copyfileobj(t.extractfile(x),open(b,'wb')); break
    t,z=Table.read(a),Table.read(b); d=pd.DataFrame({k:np.asarray(t[k],'f8') if k in t.colnames else np.full(len(t),np.nan) for k in A.columns if k not in ('field','mosaic','z_phot','z_spec','mass','r50','ba')}); d['field'],d['mosaic']='GOODS-S',m
    X=lambda r,e: np.c_[np.asarray(r)*np.cos(np.radians(27.8)),np.asarray(e)]*3600; s,i=cKDTree(X(z['ra'],z['dec'])).query(X(d.ra,d.dec)); ok=s<.2
    for k in ('z_phot','z_spec','mass'): d[k]=np.where(ok,np.asarray(z[k],float)[i],np.nan) if k in z.colnames else np.nan
    d['r50']=d.flux_radius*.04; d['ba']=d.b_image/d.a_image; print('added',len(d),'redshift matched',ok.mean().round(3)); A=pd.concat([A,d],ignore_index=True); A.to_parquet(D('cat','all.tmp')); os.replace(D('cat','all.tmp'),D('cat','all.parquet')); del t,z; os.remove(a); os.remove(b)
p=pd.read_csv(D('SEALED_shamir_list.csv'),usecols=['n','ra','dec']); p.loc[p.ra<4,'ra']+=50; c=A[(A.field=='GOODS-S')&(A.mag_auto<27)]; X=lambda r,e: np.c_[np.asarray(r)*np.cos(np.radians(27.8)),np.asarray(e)]*3600
s,j=cKDTree(X(c.ra,c.dec)).query(X(p.ra,p.dec),k=6); g=np.where(s<1.,c.mag_auto.values[j]+1.5*s,99); b=g.argmin(1); ok=g.min(1)<99; q=c.iloc[j[np.arange(len(p)),b]].reset_index().rename(columns={'index':'cat_idx'})[['cat_idx','mosaic','ra','dec','mag_auto','r50','ba','z_phot','z_spec']]; q['n'],q['matched'],q['sep']=p.n.values,ok,s[np.arange(len(p)),b]; q.loc[~ok,['ra','dec','r50']]=np.c_[p.ra[~ok],p.dec[~ok],np.full((~ok).sum(),.35)]; q.to_parquet(D('cat','published.parquet'))
u=q[q.n<=263]; v=u[u.matched]; print('published 263: matched',len(v),v.mosaic.value_counts().to_dict(),'mag med/max',v.mag_auto.median().round(1),v.mag_auto.max().round(1),'z med',v.z_phot.median().round(2),'z<.5/.5-1.5/1.5-3/>3',[int(((v.z_phot>a)&(v.z_phot<=b)).sum()) for a,b in ((0,.5),(.5,1.5),(1.5,3),(3,20))],'pass our cut',int(((v.mag_auto<24.5)&(v.r50>.2)&(v.ba>.45)).sum()),'repeats',int(v.cat_idx.duplicated().sum()))
