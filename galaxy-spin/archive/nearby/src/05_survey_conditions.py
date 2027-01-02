"""Per-sky-cell (HEALPix nside=64) r-band observing conditions from DR9 annotated CCD tables + per-brick depth/seeing/EBV."""
import numpy as np, pandas as pd, sys
from astropy.table import Table
from common import *; from dipole import pix
def ccd(cams):
    L=[]
    for c in cams:
        t=Table.read(D('survey',f'ccds-{c}.fits.gz')); f=np.char.strip(np.asarray(t['filter']).astype(str)); ok=(f=='r' if c!='mosaic' else f=='z')&(np.asarray(t['ccd_cuts'])==0)
        t=t[ok]; L.append(pd.DataFrame(dict(p=pix(t['ra_center'],t['dec_center'],64),airmass=np.asarray(t['airmass'],float),fwhm=np.asarray(t['fwhm'],float)*np.asarray(t['pixscale_mean'],float),ell=np.asarray(t['psf_ell'],float),th=np.asarray(t['psf_theta'],float),mjd=np.asarray(t['mjd_obs'],float))))
    d=pd.concat(L); d=d[np.isfinite(d).all(axis=1)]; d['e1']=d.ell*np.cos(2*np.radians(d.th)); d['e2']=d.ell*np.sin(2*np.radians(d.th)); g=d.groupby('p'); return g[['airmass','fwhm','ell','e1','e2','mjd']].mean().assign(nccd=g.size())
if __name__=='__main__':
    ccd(['90prime']).to_parquet(D('survey','cells_bass_r.parquet')); ccd(['mosaic']).to_parquet(D('survey','cells_mzls_z.parquet')); ccd(['decam']).to_parquet(D('survey','cells_decam_r.parquet'))
    for r in ('north','south'):
        t=Table.read(D('survey',f'bricks-{r}.fits.gz')); t[['brickid','psfsize_g','psfsize_r','psfsize_z','galdepth_r','nexp_r','ebv','nobjs']].to_pandas().to_parquet(D('survey',f'bricks_{r}.parquet'))
    print('conditions done')
