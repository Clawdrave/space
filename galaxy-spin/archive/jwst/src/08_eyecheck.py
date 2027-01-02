"""Blind eye check. 'make': contact sheets of accepted galaxies, each image mirrored at random (key sealed), so neither the sheet nor the calls reveal the true direction.
'make PUB': the same for the published 263. 'mark FILE': compare calls (Z/S/?) with the network; prints agreement only."""
import json, glob, numpy as np, pandas as pd
from PIL import Image, ImageDraw
from common import *
sys.path.insert(0,os.path.join(ROOT,'src'))   # our own sample.py, not the low-redshift one
def im8(a,s=6.):
    a=a.astype(float); b=np.median(np.r_[a[:6].ravel(),a[-6:].ravel(),a[:,:6].ravel(),a[:,-6:].ravel()]); a=np.clip(a-b,-.02,None); return (np.clip(np.arcsinh(s*a/max(np.percentile(a[40:88,40:88],99.5),1e-6))/np.arcsinh(s),0,1)*255).astype(np.uint8)
def get(tag,idx,mos):
    o={}
    for k in 'SL':
        for p in glob.glob(D('cw','*.npz')) if mos=='cosmos-web' else glob.glob(D('cut',f'{tag}{mos}-*.npz')):
            b=os.path.basename(p); b=b.split('_')[0] if mos=='cosmos-web' else b[:-4].rsplit('-',1)[1]
            if ('S' if b in ('f200w','F150W') else 'L')!=k or b=='f444w' or 'tmp' in p: continue
            z=np.load(p); i=np.where(z['idx']==idx)[0]
            if len(i) and z['zf'][i[0]]<.02: u=z['u8' if 'u8' in z.files else 'ims'][i[0]]; o[k]=((np.sinh(u.astype(np.float32)/255*(np.arcsinh(2.4)+np.arcsinh(64.))-np.arcsinh(2.4)))/8 if 'u8' in z.files else u.astype(np.float32)); break
    return o
def enh(a):
    """arm-enhanced view: divide out the smooth light (isotropic filter, so it cannot favour a direction)"""
    from scipy.ndimage import gaussian_filter as G
    a=a.astype(float); b=np.median(np.r_[a[:6].ravel(),a[-6:].ravel()]); a=G(a-b,.8); r=(a-G(a,7))/(G(a,7)+.06); return (np.clip((r+.45)/1.1,0,1)*255).astype(np.uint8)
def sheet(rows,tag,name,key):
    """12 galaxies per sheet: short-wave band, and arm-enhanced mean of both bands; central 6 half-light radii"""
    W,H,Z=4,3,236
    for s in range(0,len(rows),W*H):
        S=Image.new('L',(W*(2*Z+8),H*(Z+20)),255); d=ImageDraw.Draw(S)
        for n,(idx,mos) in enumerate(rows[s:s+W*H]):
            o=get(tag,idx,mos); m=key[s+n]
            if tag and len(o)<2: o={**get(tag,idx,'gds-sw-grizli-v7.0' if mos.startswith('gds-grizli') else 'gds-grizli-v7.2'),**o}
            x,y=n%W*(2*Z+8),n//W*(Z+20)
            if o: v=[im8(o.get('S',next(iter(o.values())))),enh(sum(o.values())/len(o))]
            else: v=[]
            for c,a in enumerate(v): a=a[:,::-1] if m else a; S.paste(Image.fromarray(a[21:107,21:107]).resize((Z,Z),Image.BICUBIC),(x+c*(Z+1),y+16))
            d.text((x+3,y+2),str(s+n),fill=0)
        S.save(D(f'eye_{name}_{s//(W*H)}.png'))
if __name__=='__main__':
    rg=np.random.default_rng(int.from_bytes(os.urandom(8),'little'))
    if sys.argv[1]=='make' and len(sys.argv)==2:
        from sample import *; d=table(); d['ok']=label(d); sd=int(os.environ.get('ROUND','1'))*10
        if sd>10:   # later rounds: fresh galaxies only
            for f in glob.glob(D('SEALED','eyekey_acc_round*.pq')): u=pd.read_parquet(f); bad=np.hypot(d.ra.values[:,None]-u.ra.values[None],d.dec.values[:,None]-u.dec.values[None]).min(1)<1e-4; d.loc[bad,'ok']=False
        C=pd.concat([d[d.ok&(d.z>1)&(d.z<=1.5)].sample(16,random_state=sd+1),d[d.ok&(d.z>1.5)].sample(24,random_state=sd+2),d[d.ok&(d.z<=1)].sample(8,random_state=sd+3)]).sample(frac=1,random_state=sd+4)
        raw=pd.read_parquet(D('cat','all.parquet')); m=rg.random(len(C))<.5
        idx=[]
        for r in C.itertuples():
            if r.src=='CW': w=pd.read_parquet(D('cat','cosmosweb.parquet')); idx.append(int(np.hypot(w.ra-r.ra,w.dec-r.dec).idxmin()))
            else: q=raw[raw.mosaic==r.mosaic]; idx.append(int(np.hypot(q.ra-r.ra,q.dec-r.dec).idxmin()))
        pd.DataFrame(dict(idx=idx,mosaic=C.mosaic.values,mir=m,q=C.q.values,z=C.z.values,field=C.field.values,ra=C.ra.values,dec=C.dec.values)).to_parquet(D('SEALED','eyekey_acc.pq')); sheet(list(zip(idx,C.mosaic)),'','acc',m); print('sheets',int(np.ceil(len(C)/12)),'z>1:',int((C.z>1).sum()))
    elif sys.argv[1]=='make':
        p=pd.read_parquet(D('cat','published.parquet')); os.makedirs(D('SEALED'),exist_ok=True); p=p[p.n<=263].sample(frac=1,random_state=8).rename_axis('row').reset_index(); m=rg.random(len(p))<.5; p['mir']=m; p.to_parquet(D('SEALED','eyekey_pub.pq')); I=[]
        for r in p.itertuples():   
            I.append((r.row,r.mosaic))   # row = index of published.parquet, which is what the PUB cutout files store
        sheet(I[:72],'PUB-','pub',m); print('sheets 6, galaxies 72 of',len(p))
    else:
        c=json.load(open(sys.argv[2])); k=pd.read_parquet(D('SEALED','eyekey_acc.pq')); v=pd.Series([c[str(i)] for i in range(len(k))]); t=np.where((k.q>.5)^k.mir,'Z','S'); j=v.isin(['Z','S']).values; ok=(v.values==t)
        print(f'judged {j.sum()} of {len(k)}; agree with network {ok[j].sum()} = {ok[j].mean():.3f}'); h=(k.z>1).values; print(f'  z>1: judged {(j&h).sum()} of {h.sum()}, agree {ok[j&h].sum()}'); print('  disagreements at numbers',np.where(j&~ok)[0].tolist()); json.dump(dict(shown=len(k),judged=int(j.sum()),agree=int(ok[j].sum()),z1_judged=int((j&h).sum()),z1_agree=int(ok[j&h].sum())),open(R('eyecheck.json'),'w'))
