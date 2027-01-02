import numpy as np, pandas as pd
from common import *; from dipole import pix, gal
def attach(d):
    l,b=gal(d.ra.values,d.dec.values); d=d.assign(l=l,b=b,brickid=[int(i.split('_')[0]) for i in d.index]); d['north']=(d.dec>32.375)&(d.b>0)
    d['region']=np.where(d.north,'BASS/MzLS (N)',np.where(d.b>0,'DECam NGC',np.where((d.dec<2)&((d.ra>300)|(d.ra<100))&(d.dec<-15),'DECam SGC south/DES','DECam SGC equatorial')))
    B={r:pd.read_parquet(D('survey',f'bricks_{r}.parquet')).drop_duplicates('brickid').set_index('brickid') for r in ('north','south')}
    C={True:pd.read_parquet(D('survey','cells_bass_r.parquet')),False:pd.read_parquet(D('survey','cells_decam_r.parquet'))}; p=pix(d.ra.values,d.dec.values,64)
    for c in ('psfsize_r','galdepth_r','ebv','nexp_r'): d[c]=np.where(d.north,B['north'][c].reindex(d.brickid).values,B['south'][c].reindex(d.brickid).values)
    for c in ('airmass','ell','e1','e2','mjd'): d[c]=np.where(d.north,C[True][c].reindex(p).values,C[False][c].reindex(p).values)
    d['absb']=d.b.abs(); return d
