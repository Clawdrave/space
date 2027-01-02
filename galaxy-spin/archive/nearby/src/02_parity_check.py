"""Are the mirror images in true sky orientation in both survey halves? Correlate each with the official
Legacy Survey cutout at the same RA/Dec in all 8 flip/rotation states and several pixel scales."""
import pyarrow.parquet as pq, fsspec, io, time, requests, numpy as np, pandas as pd
from PIL import Image
from common import *
m=pd.read_parquet(D('gzdesi','gzdesi_slim.parquet'),columns=['dr8_id','ra','dec','has-spiral-arms_yes_fraction','est_petro_th50']).set_index('dr8_id')
fs=fsspec.filesystem('http',block_size=2**23)
p=pq.ParquetFile(fs.open('https://huggingface.co/datasets/Smith42/galaxies/resolve/main/with_crops/train-00001-of-00237.parquet'))
rows=[]
for g in range(4): rows+=p.read_row_group(g,columns=['image','image_crop','dr8_id','galaxy_size']).to_pylist()
t=pd.DataFrame(rows).join(m,on='dr8_id'); t=t[t['has-spiral-arms_yes_fraction']>.5]
t=pd.concat([t[t.dec>33].head(5),t[(t.dec<33)&(t.dec>0)].head(4),t[t.dec<0].head(5)])
T={'id':lambda a:a,'flipLR':np.fliplr,'flipUD':np.flipud,'rot180':lambda a:np.rot90(a,2),'rot90':np.rot90,'rot270':lambda a:np.rot90(a,3),'transp':np.transpose,'antitr':lambda a:np.rot90(np.transpose(a),2)}
def z(a): a=a-a.mean(); return a/np.sqrt((a*a).sum())
for _,r in t.iterrows():
    for k in range(8):
        q=requests.get('https://www.legacysurvey.org/viewer/cutout.jpg',params=dict(ra=r.ra,dec=r.dec,layer='ls-dr9',pixscale=.262,size=512),timeout=60)
        if q.status_code==200: break
        time.sleep(3)
    else: print('limited'); continue
    b=np.asarray(Image.open(io.BytesIO(q.content)).convert('L'),float)
    a=np.asarray(Image.open(io.BytesIO(r['image']['bytes'])).convert('L'),float); c=Image.open(io.BytesIO(r['image_crop']['bytes']))
    res={n:float((z(f(a)[156:356,156:356])*z(b[156:356,156:356])).sum()) for n,f in T.items()}
    best=sorted(res,key=res.get)[::-1]; print(r.dr8_id,f'dec {r.dec:6.1f} size {r.galaxy_size} crop {c.size}',[(n,round(res[n],3)) for n in best[:3]],flush=True)
    time.sleep(1.5)
