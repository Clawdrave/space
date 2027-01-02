"""Stream gzipped mosaics, cut candidates on the fly (nothing large is stored). Output: North up, East left, 128 px = 9 r50, built from each mosaic's own WCS. Usage: 02_cutouts.py mosaic band [mosaic band ...]"""
import time, zlib, requests, warnings, numpy as np, pandas as pd
from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates
from common import *
warnings.filterwarnings('ignore'); B='https://s3.amazonaws.com/grizli-v2/JwstMosaics/v7/'; N=128
def sel(d): return (d.mag_auto<24.5)&(d.r50>.2)&(d.ba>.45)
def affine(w,ra,dec):
    """pixel position and d(pixel)/d(East,North arcsec) from the header WCS"""
    p0=np.stack(w.all_world2pix(ra,dec,0),1); e=np.stack(w.all_world2pix(ra+1/3600/np.cos(np.radians(dec)),dec,0),1)-p0; n=np.stack(w.all_world2pix(ra,dec+1/3600,0),1)-p0; return p0,np.stack([e,n],2)
def cut(A,x0,y0,J,fov):
    px=fov/N; os_=max(1,int(np.ceil(px*np.hypot(*J[:,1])/1.2))); m=N*os_; c=((np.arange(m)+.5)/m-.5)*fov; E=-c[None,:]; U=-c[:,None]   # column -> East decreases, row -> North decreases
    im=map_coordinates(A,[y0+J[1,0]*E+J[1,1]*U,x0+J[0,0]*E+J[0,1]*U],order=1,mode='constant',cval=0.); return im.reshape(N,os_,N,os_).mean((1,3))
class Stream:
    def __init__(s,u): s.u=u; s.o=0; s.z=zlib.decompressobj(31); s.b=bytearray(); s.end=False; s.it=None; s.tot=None
    def more(s):
        for k in range(12):
            try:
                if s.it is None: r=requests.get(s.u,stream=True,timeout=60,headers={'Range':f'bytes={s.o}-','User-Agent':'generic-python-client'}); r.raise_for_status(); s.tot=s.tot or s.o+int(r.headers['Content-Length']); s.it=r.iter_content(1<<20)
                c=next(s.it,None)
                if c is None:
                    if s.o<s.tot: raise IOError('short read')
                    s.end=True; assert s.z.eof,'gzip stream incomplete'; return
                s.o+=len(c); s.b+=s.z.decompress(c); return
            except (requests.RequestException,IOError) as e: s.it=None; print('  retry',type(e).__name__,s.o,flush=True); time.sleep(3*(k+1))
        raise RuntimeError('gave up')
    def take(s,n):
        while len(s.b)<n and not s.end: s.more()
        v=bytes(s.b[:n]); del s.b[:n]; return v
def run(m,b,lst=None,tag=''):
    out=D('cut',f'{tag}{m}-{b}.npz')
    if os.path.exists(out): return print(m,b,'have')
    t0=time.time(); d=pd.read_parquet(D('cat','all.parquet')); d=d[(d.mosaic==m)&sel(d)] if lst is None else pd.read_parquet(lst); s=Stream(f'{B}{m}-{b}-clear_drc_sci.fits.gz'); h=b''
    while True:
        h+=s.take(2880)
        if b'END'+b' '*77 in h[-2880:]: break
    H=fits.Header.fromstring(h.decode('latin1')); w=WCS(H,relax=True); nx,ny=H['NAXIS1'],H['NAXIS2']; det=np.linalg.det(w.pixel_scale_matrix); assert H['BITPIX']==-32
    p,J=affine(w,d.ra.values,d.dec.values); fov=9*np.clip(d.r50.values,.2,2.); half=np.ceil(fov/2*1.4143*np.sqrt(abs(np.linalg.det(J)))+3).astype(int); o=np.argsort(p[:,1]-half); ims=np.zeros((len(d),N,N),np.float16); zf=np.ones(len(d)); sc=np.zeros(len(d)); CH=1024; hm=int(half.max()); buf=np.zeros((0,nx),np.float32); y0=0; rd=0; q=0
    lo=np.clip(p[:,1]-half,0,None).astype(int); hi=np.clip(p[:,1]+half+1,None,ny).astype(int); o=np.argsort(hi); q=0
    while rd<ny and q<len(o):
        k=min(CH,ny-rd); a=np.frombuffer(s.take(4*nx*k),'>f4').reshape(k,nx).astype(np.float32); np.nan_to_num(a,copy=False); keep=max(y0,rd-2*hm-2); buf=np.concatenate([buf[keep-y0:],a]); y0=keep; rd+=k
        while q<len(o) and hi[o[q]]<=rd:
            i=o[q]; q+=1; xl,xh=int(max(p[i,0]-half[i],0)),int(min(p[i,0]+half[i]+2,nx))
            if xh-xl<8 or hi[i]-lo[i]<8: continue
            A=buf[lo[i]-y0:hi[i]-y0,xl:xh]; im=cut(A,p[i,0]-xl,p[i,1]-lo[i],J[i],fov[i]); zf[i]=(im==0).mean(); sc[i]=max(np.percentile(im[40:88,40:88],99),1e-9); ims[i]=np.clip(im/sc[i],-50,50)
    while not s.end: s.more(); s.b.clear()      # read to the end so the gzip checksum is verified
    room(); np.savez(out+'.tmp.npz',idx=d.index.values,ims=ims,zf=zf,sc=sc,det=det); os.replace(out+'.tmp.npz',out); print(f'{m} {b} n={len(d)} covered={(zf<.02).sum()} det={det:.2e} {s.tot/1e9:.2f} GB in {time.time()-t0:.0f}s',flush=True)
if __name__=='__main__':
    os.makedirs(D('cut'),exist_ok=True); a=sys.argv[1:]
    if a[0]=='published':   # the 263 (+82 manual) galaxies printed in arXiv:2502.18781, positions only
        for m in ('gds-grizli-v7.2','gds-sw-grizli-v7.0'):
            for b in a[1:]: run(m,b,D('cat','published.parquet'),'PUB-')
    else:
        for m,b in zip(a[::2],a[1::2]): run(m,b)
    print('CUT DONE')
