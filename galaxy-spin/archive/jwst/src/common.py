import os, sys
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); BULK=os.environ.get('JWST_BULK',os.path.join(ROOT,'bulk'))   # mosaics, cutouts, weights and sealed scores live outside this folder
LOWZ=os.environ.get('SPIN_BULK','')                                                                                             # bulk folder of leads/galaxy-spin (training images)
D=lambda *p: os.path.join(BULK,*p)
def R(*p): return os.path.join(ROOT,'results',*p)
def F(*p): return os.path.join(ROOT,'figures',*p)
sys.path.insert(0,os.path.join(os.path.dirname(ROOT),'galaxy-spin','src'))   # read-only reuse of the low-z network and dipole code
def room(gb=15.7):
    """pause while the shared disk is nearly full"""
    import shutil,time
    while shutil.disk_usage(BULK).free<gb*1e9*1.0737: print('disk low, waiting',flush=True); time.sleep(60)
import numpy as _np
_a,_b=_np.arcsinh(2.4),_np.arcsinh(64.)      # 8-bit asinh packing of x in [-0.3, 8]; 1 = bright central level of the galaxy
def pack(x): return _np.round(255*(_np.arcsinh(8*_np.clip(_np.asarray(x,_np.float32),-.3,8))+_a)/(_a+_b)).astype(_np.uint8)
def ims(z): return (_np.sinh(z['u8'].astype(_np.float32)/255*(_a+_b)-_a)/8).astype(_np.float32) if 'u8' in z.files else z['ims'].astype(_np.float32)
