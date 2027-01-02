"""Repack raw cutout arrays as JPEG q95 inside npz (about 7x smaller). load_cut() in common.py reads either form."""
import glob, io, os, numpy as np, multiprocessing as mp
from PIL import Image
from common import *
def f(p):
    z=np.load(p,allow_pickle=False)
    if 'jpg' in z.files: return 0
    b=[]; 
    for a in z['ims']: o=io.BytesIO(); Image.fromarray(a).save(o,'JPEG',quality=95,subsampling=0); b.append(o.getvalue())
    off=np.cumsum([0]+[len(x) for x in b]); ids=z['ids']; z.close(); np.savez(p+'.tmp.npz',ids=ids,jpg=np.frombuffer(b''.join(b),np.uint8),off=off); q=np.load(p+'.tmp.npz'); assert len(q['ids'])==len(q['off'])-1==len(ids); q.close(); os.replace(p+'.tmp.npz',p); return 1
if __name__=='__main__':
    with mp.Pool(6) as P: print('repacked',sum(P.imap_unordered(f,[x for x in sorted(glob.glob(D('cutouts','s*.npz'))+glob.glob(D('train_gzd','t*.npz'))) if 'tmp' not in x])))
