"""Stream image shards from the public GZ DESI mirror; keep only target galaxies, cropped to FOV = 9 x r50
(24-134 arcsec) and resampled to 128x128. Nothing else is stored. Usage: 04_extract_images.py first last nproc"""
import sys, io, os, time, numpy as np, pandas as pd, multiprocessing as mp
from common import *
PIX=.262; OUT=128
URL='https://huggingface.co/datasets/Smith42/galaxies/resolve/main/with_crops/train-%05d-of-00237.parquet'
def work(s):
    import pyarrow.parquet as pq, fsspec
    from PIL import Image
    try:
        import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
    except Exception: pass
    fn=D('cutouts',f's{s:03d}.npz')
    if os.path.exists(fn): return s,0,0
    T=pd.read_parquet(D('targets.parquet'),columns=['dr8_id','est_petro_th50']).set_index('dr8_id').est_petro_th50.to_dict()
    t0=time.time(); ids=[]; ims=[]
    fs=fsspec.filesystem('http',cache_type='none',block_size=2**20)
    def op(): return pq.ParquetFile(fs.open(URL%s,cache_type='none'),pre_buffer=True)
    for a in range(8):
        try: p=op(); break
        except Exception: time.sleep(5*(a+1))
    n=p.metadata.num_row_groups
    for i in range(0,n,8):
        for a in range(8):
            try: tb=p.read_row_groups(list(range(i,min(n,i+8))),columns=['image','dr8_id'],use_threads=False); break
            except Exception as e:
                time.sleep(5*(a+1))
                try: p=op()
                except Exception: pass
        else: raise RuntimeError(f'shard {s} rg {i}')
        k=tb['dr8_id'].to_pylist(); im=tb['image']
        for j,x in enumerate(k):
            if x in T:
                h=np.clip(9*T[x],24,134)/PIX/2; I=Image.open(io.BytesIO(im[j].as_py()['bytes'])).convert('RGB'); c=I.size[0]/2
                ims.append(np.asarray(I.resize((OUT,OUT),Image.LANCZOS,box=(c-h,c-h,c+h,c+h)),np.uint8)); ids.append(x)
    np.savez(fn+'.tmp.npz',ids=np.array(ids),ims=np.stack(ims)); os.replace(fn+'.tmp.npz',fn); return s,len(ids),time.time()-t0
if __name__=='__main__':
    a,b,k=map(int,sys.argv[1:4])
    with mp.Pool(k,maxtasksperchild=4) as P:
        for r in P.imap_unordered(work,range(a,b)): print('shard %d kept %d in %.0fs'%r,flush=True)
    print('EXTRACT DONE',flush=True)
