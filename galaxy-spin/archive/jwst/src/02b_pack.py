"""Repack finished cutout files to 8-bit asinh (half the disk). Skips files being written."""
import glob, time, numpy as np
from common import *
n=0
for p in glob.glob(D('cut','*.npz'))+glob.glob(D('cw','*.npz')):
    if 'tmp' in p or time.time()-os.path.getmtime(p)<20: continue
    with np.load(p) as z:
        if 'u8' in z.files: continue
        d={k:z[k] for k in z.files if k!='ims'}; x=z['ims'].astype(np.float32)
    d['u8']=pack(x); t=p+'.pk.npz'; np.savez(t,**d)
    with np.load(t) as q: e=np.abs(ims(q)-np.clip(x,-.3,8)); assert len(x)==0 or e.max()<.16, e.max(); med=float(np.median(e)) if len(x) else 0
    os.replace(t,p); n+=1; print(os.path.basename(p),'median rounding error %.4f of galaxy brightness'%med) if n<4 else None
print('packed',n)
