"""Train on Galaxy Zoo 1 votes with JWST-like degradation. Fold k of the sky is held out and reported, clean and degraded. Usage: 04_train.py k epochs"""
import glob, time, numpy as np, pandas as pd
from net import *
k,EP=int(sys.argv[1]),int(sys.argv[2]); torch.manual_seed(700+k); rg=np.random.default_rng(700+k); dev='cuda'; torch.cuda.set_per_process_memory_fraction(.2); g=torch.Generator(dev).manual_seed(k)
import io; from PIL import Image
from dipole import pix
L_=lambda *p: os.path.join(LOWZ,'data',*p)
# images stay JPEG-compressed in memory (0.5 GB instead of 11 GB) and are decoded per batch
T=pd.read_parquet(L_('targets.parquet'),columns=['dr8_id','ra','dec','gz1_row']).set_index('dr8_id'); T=T[T.gz1_row>=0]; G=pd.read_csv(L_('jia2023','reduced_gz1.csv'),usecols=['p_cw_gz','p_acw_gz','n_vote']).values; X=[];Y=[];Fo=[];seen=set()
for f in sorted(glob.glob(L_('cutouts','s*.npz')))+sorted(glob.glob(L_('train_gzd','t*.npz'))):
    z=np.load(f); ids=z['ids']; ok=(T.index.get_indexer(pd.Index(ids))>=0)&np.array([i not in seen for i in ids]); seen.update(ids[ok].tolist())
    if not ok.any(): continue
    if 'jpg' in z.files: j,o=z['jpg'].tobytes(),z['off']; X+=[j[o[i]:o[i+1]] for i in np.where(ok)[0]]
    else:
        for a in z['ims'][ok]: q=io.BytesIO(); Image.fromarray(a).save(q,'JPEG',quality=95); X.append(q.getvalue())
    t=T.loc[ids[ok]]; Y.append(G[t.gz1_row.values]); Fo.append(pix(t.ra.values,t.dec.values,4)%3)
Y,Fo=np.concatenate(Y).astype(np.float32),np.concatenate(Fo); assert len(X)==len(Y)
from concurrent.futures import ThreadPoolExecutor; PL=ThreadPoolExecutor(4); dec=lambda i: np.asarray(Image.open(io.BytesIO(X[i])))
def batch(j): return torch.from_numpy(np.stack(list(PL.map(dec,j))))
tr=np.where(Fo!=k)[0]; va=np.where(Fo==k)[0][:10000]
L=np.c_[Y[:,0],Y[:,1],np.clip(1-Y[:,0]-Y[:,1],0,1)]; L/=L.sum(1,keepdims=True); print(f'fold {k}: train {len(tr)} val {len(va)}',flush=True)
net=Net().to(dev).to(memory_format=torch.channels_last); BS=256; st=len(tr)//BS; opt=torch.optim.AdamW(net.parameters(),1e-3,weight_decay=.05); sch=torch.optim.lr_scheduler.OneCycleLR(opt,2.5e-3,total_steps=st*EP,pct_start=.15)
ema={n:p.detach().clone() for n,p in net.state_dict().items()}; Lt=torch.from_numpy(L.astype(np.float32)); t0=time.time(); step=0; prep=lambda u: u.to(dev,non_blocking=True).permute(0,3,1,2).float()/255
def ev(n,deg):
    n.eval(); P=[]; gg=torch.Generator(dev).manual_seed(9)
    with torch.no_grad(), torch.autocast('cuda',dtype=torch.bfloat16):
        for i in range(0,len(va),128): x=prep(batch(va[i:i+128])); x=degrade(x,gg) if deg else x.mean(1,keepdim=True); P.append(torch.softmax(n(warp(norm(x.float()),torch.zeros(len(x),device=dev))).float(),1).cpu())
    P=torch.cat(P).numpy(); V=L[va]; s=V[:,:2].max(1)>.8; q=P[:,0]/(P[:,0]+P[:,1]); ag=(q>.5)==(V[:,0]>V[:,1]); c=(np.abs(q-.5)>.4)&(P[:,:2].sum(1)>.5); return f'clear votes {ag[s].mean():.4f} (n={s.sum()}), after cut {ag[s&c].mean():.4f} (n={(s&c).sum()}), accepted {c.mean():.3f}'
for e in range(EP):
    net.train(); pm=rg.permutation(tr)
    js=[np.sort(pm[i*BS:(i+1)*BS]) for i in range(st)]; Q=ThreadPoolExecutor(1); fut=Q.submit(batch,js[0])
    for i in range(st):
        j=js[i]; nxt=fut; fut=Q.submit(batch,js[i+1]) if i+1<st else None; y=Lt[j].to(dev); n=len(j); r=lambda a,b: torch.rand(n,device=dev)*(b-a)+a
        with torch.no_grad(): x=warp(norm(degrade(prep(nxt.result()),g)),r(0,6.28319),r(.6,1.15),torch.stack([r(-.08,.08),r(-.08,.08)],1))
        with torch.autocast('cuda',dtype=torch.bfloat16): o=net(x.contiguous(memory_format=torch.channels_last))
        ls=-(y*F.log_softmax(o.float(),1)).sum(1).mean(); opt.zero_grad(set_to_none=True); ls.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(),2.); opt.step(); sch.step(); step+=1; dk=max(.002,9/(10+step))
        for a,b in net.state_dict().items():
            if b.dtype.is_floating_point: ema[a].lerp_(b,dk)
            else: ema[a].copy_(b)
    if e%4==3 or e==EP-1 or e==0: torch.cuda.empty_cache(); m=Net().to(dev); m.load_state_dict(ema); print(f'ep {e+1} loss {ls.item():.3f} {time.time()-t0:.0f}s | clean: {ev(m,0)} | degraded: {ev(m,1)}',flush=True)
torch.save(ema,D(f'net{k}.pt')); print('TRAIN DONE',k,flush=True)
