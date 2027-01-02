"""Train fold k on GZ1 vote fractions, excluding every galaxy whose sky block belongs to fold k. Usage: 07_train.py fold epochs"""
import sys, glob, time, numpy as np, pandas as pd, torch, torch.nn.functional as F
from common import *; from dipole import pix; from model import *
k,EP=int(sys.argv[1]),int(sys.argv[2]); torch.manual_seed(100+k); rg=np.random.default_rng(100+k); dev='cuda'
T=pd.read_parquet(D('targets.parquet'),columns=['dr8_id','ra','dec','gz1_row']).set_index('dr8_id'); T=T[T.gz1_row>=0]
G=pd.read_csv(D('jia2023','reduced_gz1.csv'),usecols=['p_cw_gz','p_acw_gz','n_vote']).values
X=[];Y=[];Fo=[];seen=set()
for f in sorted(glob.glob(D('cutouts','s*.npz')))+sorted(glob.glob(D('train_gzd','t*.npz'))):
    if f.endswith('.tmp.npz'): continue
    ids,IM=load_cut(f); ok=(T.index.get_indexer(pd.Index(ids))>=0)&np.array([i not in seen for i in ids]); seen.update(ids[ok].tolist()); t=T.loc[ids[ok]]; X.append(IM[ok]); Y.append(G[t.gz1_row.values]); Fo.append(pix(t.ra.values,t.dec.values,4)%3)
X=np.concatenate(X);Y=np.concatenate(Y).astype(np.float32);Fo=np.concatenate(Fo); tr=np.where(Fo!=k)[0]; va=np.where(Fo==k)[0][:12000]
L=np.c_[Y[:,0],Y[:,1],np.clip(1-Y[:,0]-Y[:,1],0,1)]; L/=L.sum(1,keepdims=True)
w=np.where(L[:,:2].sum(1)>.5,1.,.6); print(f'fold {k}: train {len(tr)} val {len(va)} spirals(>.5) in train {(L[tr,:2].sum(1)>.5).sum()}',flush=True)
net=Spin().to(dev).to(memory_format=torch.channels_last); BS=256; st=len(tr)//BS; opt=torch.optim.AdamW(net.parameters(),1e-3,weight_decay=.05); sch=torch.optim.lr_scheduler.OneCycleLR(opt,2.5e-3,total_steps=st*EP,pct_start=.15)
ema={n:p.detach().clone() for n,p in net.state_dict().items()}; Xt=torch.from_numpy(X); Lt=torch.from_numpy(L.astype(np.float32)); wt=torch.from_numpy(w.astype(np.float32)); t0=time.time(); step=0
def ev(n):
    n.eval(); P=[]
    with torch.no_grad(), torch.autocast('cuda',dtype=torch.bfloat16):
        for i in range(0,len(va),512): x=prep(Xt[va[i:i+512]].to(dev)); P.append(torch.softmax(n(warp(x,torch.zeros(len(x),device=dev))).float(),1).cpu())
    P=torch.cat(P).numpy(); V=L[va]; sp=V[:,:2].sum(1); s=(V[:,:2].max(1)>.8); q=P[:,0]/(P[:,0]+P[:,1]); ag=((q>.5)==(V[:,0]>V[:,1]))
    c=(np.abs(q-.5)>.4)&(P[:,:2].sum(1)>.5); return f'CE {-(V*np.log(P+1e-7)).sum(1).mean():.4f} winding agreement: clear votes {ag[s].mean():.4f} (n={s.sum()}), accepted by cut & clear {ag[s&c].mean():.4f} (n={(s&c).sum()}), accepted frac {c.mean():.3f}'

for e in range(EP):
    net.train(); pm=rg.permutation(tr)
    for i in range(st):
        j=np.sort(pm[i*BS:(i+1)*BS]); x=prep(Xt[j].to(dev,non_blocking=True)); y=Lt[j].to(dev); n=len(j); r=lambda a,b: torch.rand(n,device=dev)*(b-a)+a
        x=warp(x,r(0,6.28319),r(.75,1.1),torch.stack([r(-.06,.06),r(-.06,.06)],1)); x=x[:,torch.randperm(3,device=dev)]*r(.7,1.3)[:,None,None,None]+torch.randn_like(x)*r(0,.03)[:,None,None,None]
        with torch.autocast('cuda',dtype=torch.bfloat16): o=net(x.contiguous(memory_format=torch.channels_last))
        ls=(-(y*F.log_softmax(o.float(),1)).sum(1)*wt[j].to(dev)).mean(); opt.zero_grad(set_to_none=True); ls.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(),2.); opt.step(); sch.step()
        step+=1; dk=max(.002,9/(10+step))
        for a,b in net.state_dict().items():
            if b.dtype.is_floating_point: ema[a].lerp_(b,dk)
            else: ema[a].copy_(b)
    if e%4==3 or e==EP-1: m=Spin().to(dev); m.load_state_dict(ema); print(f'ep {e+1} loss {ls.item():.3f} {time.time()-t0:.0f}s | EMA {ev(m)}\n      raw {ev(net)}',flush=True)
torch.save(ema,R(f'spin_fold{k}.pt')); print('TRAIN DONE',k,flush=True)
