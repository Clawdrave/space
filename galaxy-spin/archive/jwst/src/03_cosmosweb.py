"""COSMOS-Web DR1 from the public CDS HiPS (full-precision FITS tiles, 0.055"/px). Candidates from COSMOS2020 (IRSA). Steps: 'list' | 'cut BAND'.
Tiles share one global HPX pixel grid and are stored mirrored (det(CD)>0); cutouts are built from that WCS so they come out North up, East left."""
import io, time, threading, requests, warnings, numpy as np, pandas as pd, concurrent.futures as cf
from astropy.io import fits; from astropy.wcs import WCS; from astropy_healpix import HEALPix; import astropy.units as u
from scipy.ndimage import map_coordinates
from common import *
warnings.filterwarnings('ignore'); H=HEALPix(2**13,order='nested'); ix=lambda r,d: np.asarray(H.lonlat_to_healpix(r*u.deg,d*u.deg)); M=192; PX=.05; UA={'User-Agent':'generic-python-client'}
def moc(f,ra,dec):
    n=np.asarray(fits.open(f)[1].data.field(0)).astype('i8'); o=(np.floor(np.log2(n/4))/2).astype(int); ok=np.zeros(len(ra),bool)
    for k in np.unique(o): ok|=np.isin(np.asarray(HEALPix(2**int(k),order='nested').lonlat_to_healpix(ra*u.deg,dec*u.deg)),n[o==k]-4**(int(k)+1))
    return ok
def lst():
    q="SELECT id,ra,dec,uvista_ks_mag,hsc_i_mag,lp_zbest,lp_zpdf,ez_z_phot,lp_type,solution_model,lp_mass_med FROM cosmos2020f WHERE ra BETWEEN 149.5 AND 150.8 AND dec BETWEEN 1.6 AND 2.9 AND uvista_ks_mag<23.7 AND lp_type=0"
    r=requests.get('https://irsa.ipac.caltech.edu/TAP/sync',params=dict(FORMAT='csv',QUERY=q),timeout=300,headers=UA); d=pd.read_csv(io.StringIO(r.text)); print('COSMOS2020 rows',len(d),d.solution_model.value_counts().to_dict())
    d=d[d.solution_model.str.strip()!='PointSource']; d=d[moc(D('mocF277.fits'),d.ra.values,d.dec.values)&moc(D('mocF150.fits'),d.ra.values,d.dec.values)].reset_index(drop=True); d['z_phot']=d.lp_zbest.fillna(d.lp_zpdf); d.to_parquet(D('cat','cosmosweb.parquet')); T=need(d); print('inside COSMOS-Web',len(d),'tiles per band',len(set(np.concatenate(T))),'z>1',(d.z_phot>1).mean())
def need(d):
    h=M*PX*1.1/2/3600; c=np.cos(np.radians(d.dec.values)); A=np.stack([ix(d.ra.values+a*h/c,d.dec.values+b*h) for a in (-1,-.33,.33,1) for b in (-1,-.33,.33,1)],1); return [np.unique(a) for a in A]
def shape(im):
    """half-light radius (arcsec) and axis ratio of the central source, from a smoothed threshold map. Spin-blind."""
    from scipy.ndimage import gaussian_filter,label
    s=gaussian_filter(im,1.5); b=np.median(im[im!=0]) if (im!=0).any() else 0; n=1.4826*np.median(np.abs(s-b))+1e-9; l,_=label(s-b>3*n); c=l[88:104,88:104]; c=c[c>0]
    if len(c)==0: return 0.,0.,0.
    m=l==np.bincount(c).argmax(); y,x=np.where(m); w=np.clip(im[m]-b,0,None); W=w.sum()
    if W<=0: return 0.,0.,0.
    xc,yc=(w*x).sum()/W,(w*y).sum()/W; C=np.cov(np.stack([x,y]),aweights=w+1e-12); e=np.linalg.eigvalsh(C); q=np.sqrt(max(e[0],0)/max(e[1],1e-9)); th=.5*np.arctan2(2*C[0,1],C[0,0]-C[1,1]); u_=(x-xc)*np.cos(th)+(y-yc)*np.sin(th); v_=-(x-xc)*np.sin(th)+(y-yc)*np.cos(th); r=np.hypot(u_,v_/max(q,.1)); o=np.argsort(r); return r[o][np.searchsorted(np.cumsum(w[o]),W/2)]*PX,q,W
def zoomto(im,r50):
    """192 px at 0.05 arcsec -> 128 px = 9 r50, same format as the other fields"""
    fov=9*min(max(r50,.2),2.); k=max(1,int(np.ceil(fov/128/PX/1.2))); m=128*k; c=((np.arange(m)+.5)/m-.5)*fov/PX+95.5; o=map_coordinates(im,np.meshgrid(c,c,indexing='ij'),order=1,mode='constant',cval=0.); return o.reshape(128,k,128,k).mean((1,3))
FIXED=[]
def place(p,h):
    """the tile number fixes its place on the sky grid. At least one F150W tile carries a label written for the wrong zoom level (half pixel size, wrong CRPIX) although its content is right, so the number wins"""
    assert p//4**13==6; q=p%4**13; x=sum(((q>>(2*k))&1)<<k for k in range(13)); y=sum(((q>>(2*k+1))&1)<<k for k in range(13)); s=2*5.3644180297852e-06; w=dict(CRPIX1=6889984.5-512*(y-7023),CRPIX2=7103488.5+512*(x-1585),CD1_1=-s,CD1_2=-s,CD2_1=s,CD2_2=-s)
    if any(abs(h[k]-v)>max(abs(v)*1e-8,1e-12) for k,v in w.items()):
        FIXED.append(int(p))
        for k,v in w.items(): h[k]=v
    return h
def cut(b):
    d=pd.read_parquet(D('cat','cosmosweb.parquet'))
    if b!='F277W': d=d.join(pd.read_parquet(D('cat','cosmosweb_shape.parquet'))); d=d[(d.r50>.2)&(d.r50<2)&(d.ba>.45)]
    T=need(d); own=ix(d.ra.values,d.dec.values)//256; L=threading.local()
    def get(p):
        for k in range(8):
            try:
                if not hasattr(L,'s'): L.s=requests.Session(); L.s.headers.update(UA)
                r=L.s.get(f'https://alasky.cds.unistra.fr/COSMOS-Web/CDS_P_COSMOS-Web_DR1_NIRCam_{b}/Norder13/Dir{p//10000*10000}/Npix{p}.fits',timeout=60)
                if r.status_code==404: return p,None
                r.raise_for_status(); f=fits.open(io.BytesIO(r.content))[0]; return p,(f.data.astype(np.float32),place(p,f.header))
            except (requests.RequestException,OSError): time.sleep(2*(k+1))
        raise RuntimeError(f'tile {p}')
    os.makedirs(D('cw'),exist_ok=True); g=np.unique(own); t0=time.time(); by=0
    with cf.ThreadPoolExecutor(6) as P:
        for n,c in enumerate(g):
            out=D('cw',f'{b}_{c}.npz'); I=np.where(own==c)[0]
            if os.path.exists(out): continue
            tl=dict(P.map(get,sorted(set(np.concatenate([T[i] for i in I]))))); by+=sum(v is not None for v in tl.values())*1.054e-3; ims=np.zeros((len(I),M,M),np.float32); g0=((np.arange(M)+.5)-M/2)*PX
            for j,i in enumerate(I):
                v=[tl[p] for p in T[i] if tl[p] is not None]
                if not v: continue
                h=v[0][1]; x0,y0=min(-int(a[1]['CRPIX1']+.5) for a in v),min(-int(a[1]['CRPIX2']+.5) for a in v); x1,y1=max(-int(a[1]['CRPIX1']+.5) for a in v),max(-int(a[1]['CRPIX2']+.5) for a in v); A=np.zeros((y1-y0+512,x1-x0+512),np.float32)
                for a,hh in v: X,Y=-int(hh['CRPIX1']+.5)-x0,-int(hh['CRPIX2']+.5)-y0; A[Y:Y+512,X:X+512]=np.nan_to_num(a)
                w=WCS(h); r,e=d.ra.values[i],d.dec.values[i]; q=np.array(w.all_world2pix([r,r+1/3600/np.cos(np.radians(e)),r],[e,e,e+1/3600],0)).T; q[:,0]+=-h['CRPIX1']-.5-x0+0; q[:,1]+=-h['CRPIX2']-.5-y0+0; J=np.c_[q[1]-q[0],q[2]-q[0]]; E,U=-g0[None,:],-g0[:,None]
                ims[j]=map_coordinates(A,[q[0,1]+J[1,0]*E+J[1,1]*U,q[0,0]+J[0,0]*E+J[0,1]*U],order=1,mode='constant',cval=0.)
            sh=np.array([shape(a) for a in ims]) if b=='F277W' else np.c_[d.r50.values[I],d.ba.values[I],np.ones(len(I))]; k=(sh[:,0]>.2)&(sh[:,0]<2)&(sh[:,1]>.45)
            z=np.stack([zoomto(a,r) for a,r in zip(ims[k],sh[k,0])]) if k.any() else np.zeros((0,128,128)); zf=(z==0).mean((1,2)); sc=np.array([max(np.percentile(a[40:88,40:88],99),1e-9) for a in z]).reshape(-1); z=np.clip(z/sc[:,None,None],-50,50) if len(z) else z
            room(); np.savez(out+'.tmp.npz',all_i=d.index.values[I],shape=sh,idx=d.index.values[I][k],ims=z.astype(np.float16),zf=zf,sc=sc,det=h['CD1_1']*h['CD2_2']-h['CD1_2']*h['CD2_1']); os.replace(out+'.tmp.npz',out)
            if n%5==0: print(f'{b} {n+1}/{len(g)} cells, {by:.2f} GB, {time.time()-t0:.0f}s',flush=True)
    if b=='F277W':
        import glob; S=[np.load(f) for f in glob.glob(D('cw','F277W_*.npz')) if 'tmp' not in f]; pd.DataFrame(np.concatenate([a['shape'] for a in S]),index=np.concatenate([a['all_i'] for a in S]),columns=['r50','ba','flux277']).to_parquet(D('cat','cosmosweb_shape.parquet'))
    print('tiles with a wrong position label, corrected:',sorted(set(FIXED))); print('CW DONE',b)
if __name__=='__main__': lst() if sys.argv[1]=='list' else cut(sys.argv[2])
