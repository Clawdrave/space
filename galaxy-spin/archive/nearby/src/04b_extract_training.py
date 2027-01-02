"""Extra training images: GZ1-labelled galaxies in mwalmsley/gz_desi (424 px, FOV ~17 r50). Central 9 r50 -> 128 px. Training only, never scored."""
import sys, io, os, time, numpy as np, pandas as pd, multiprocessing as mp
from common import *
B='https://huggingface.co/datasets/mwalmsley/gz_desi/resolve/main/'
def work(a):
    i,f=a; import pyarrow.parquet as pq, fsspec; from PIL import Image
    try:
        import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
    except Exception: pass
    fn=D('train_gzd',f't{i:03d}.npz')
    if os.path.exists(fn): return i,0,0
    T=pd.read_parquet(D('targets.parquet'),columns=['dr8_id','gz1_row']); T=set(T.dr8_id[T.gz1_row>=0]); t0=time.time(); ids=[];ims=[]
    fs=fsspec.filesystem('http'); op=lambda: pq.ParquetFile(fs.open(B+f,cache_type='none'),pre_buffer=True); p=op(); n=p.metadata.num_row_groups
    for g in range(0,n,8):
        for k in range(8):
            try: tb=p.read_row_groups(list(range(g,min(n,g+8))),columns=['image','id_str'],use_threads=False); break
            except Exception:
                time.sleep(5*(k+1))
                try: p=op()
                except Exception: pass
        else: raise RuntimeError(f)
        im=tb['image']
        for j,x in enumerate(tb['id_str'].to_pylist()):
            if x in T:
                I=Image.open(io.BytesIO(im[j].as_py()['bytes'])).convert('RGB'); s=I.size[0]; h=s*9/17/2; c=s/2; ids.append(x); ims.append(np.asarray(I.resize((128,128),Image.LANCZOS,box=(c-h,c-h,c+h,c+h)),np.uint8))
    np.savez(fn+'.tmp.npz',ids=np.array(ids),ims=np.stack(ims)); os.replace(fn+'.tmp.npz',fn); return i,len(ids),time.time()-t0
if __name__=='__main__':
    import json,urllib.request; os.makedirs(D('train_gzd'),exist_ok=True)
    fl=[s['rfilename'] for s in json.load(urllib.request.urlopen('https://huggingface.co/api/datasets/mwalmsley/gz_desi'))['siblings'] if s['rfilename'].startswith('data/')]
    with mp.Pool(5) as P:
        for r in P.imap_unordered(work,list(enumerate(fl))): print('file %d kept %d in %.0fs'%r,flush=True)
    print('TRAIN EXTRACT DONE',flush=True)
