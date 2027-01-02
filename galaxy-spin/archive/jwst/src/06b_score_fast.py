"""Same scoring as the frozen 06_score.py (its functions are imported, not copied), with two time savers that do not change results:
half precision (largest change in any probability 0.0001 on 512 GOODS-N galaxies) and skipping images with more than 2% missing pixels, which sample.py discards anyway. SEALED like 06_score.py."""
import importlib.util as iu, glob, sys, time, numpy as np, pandas as pd
from common import *
import torch
s=iu.spec_from_file_location('sc',os.path.join(ROOT,'src','06_score.py')); m=iu.module_from_spec(s); s.loader.exec_module(m); ca,cb=np.arcsinh(2.4),np.arcsinh(64.); un=lambda u: ((np.sinh(u.astype(np.float32)/255*(ca+cb)-ca))/8).astype(np.float32)
def run(f,o):
    t=time.time(); z=np.load(f); k=np.where(z['zf']<.02)[0]; A=z['u8'][k] if 'u8' in z.files else pack(z['ims'][k]); R_=[]
    with torch.autocast('cuda',dtype=torch.float16):
        for i in range(0,len(k),256): x=torch.from_numpy(un(A[i:i+256])).cuda()[:,None]; R_.append(torch.cat([m.score(x),m.score(x.flip(-1))],1).cpu().numpy())
    R_=np.concatenate(R_) if R_ else np.zeros((0,6)); d=pd.DataFrame(R_,columns=['cw','ccw','oth','mcw','mccw','moth']); d.insert(0,'idx',z['idx'][k]); d['zf']=z['zf'][k]; d['det']=float(z['det']); d.to_parquet(o+'.tmp'); os.replace(o+'.tmp',o); q=d.cw/(d.cw+d.ccw); qm=d.mcw/(d.mcw+d.mccw)
    print(os.path.basename(f),len(z['idx']),'covered',len(k),'| mean |q(I)+q(mirror)-1| = %.4f'%(q+qm-1).abs().mean(),'| spiral-like P>.5: %d'%((1-d.oth)>.5).sum(),'%.0fs'%(time.time()-t),flush=True)
for f in sorted(glob.glob(D('cut','*.npz')))+sorted(glob.glob(D('cw','*.npz'))):
    o=D('SEALED',('CW-' if os.sep+'cw'+os.sep in f else '')+os.path.basename(f)[:-4]+'.parquet')
    if 'tmp' in f or os.path.exists(o): continue
    run(f,o)
print('SCORE DONE')
