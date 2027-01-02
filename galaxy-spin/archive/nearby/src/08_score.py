"""Score every candidate with the fold model that never saw its sky block. Image at 4 random angles, mirror at 4 INDEPENDENT angles.
Writes SEALED scores (winding never printed). Arg 'mirror' randomly mirrors 50% of the input images first (image-level null)."""
import sys, glob, time, numpy as np, pandas as pd, torch
from common import *; from dipole import pix; from model import *
mode=sys.argv[1] if len(sys.argv)>1 else 'real'; dev='cuda'; torch.manual_seed(7 if mode=='real' else 8); rg=np.random.default_rng(99)
nets=[]
for k in range(3): m=Spin().to(dev); m.load_state_dict(torch.load(R(f'spin_fold{k}.pt'),map_location=dev)); nets.append(m.eval().to(memory_format=torch.channels_last))
T=pd.read_parquet(D('targets.parquet'),columns=['dr8_id','ra','dec','cand']).set_index('dr8_id'); out=[]; t0=time.time(); eq=0.
fs=[f for f in sorted(glob.glob(D('cutouts','s*.npz'))) if not f.endswith('.tmp.npz')]
if mode!='real': fs=fs[:int(sys.argv[2])]
os.makedirs(R('scores'),exist_ok=True)
for f in fs:
    cf=R('scores',mode+'_'+os.path.basename(f)[:-4]+'.parquet')
    if os.path.exists(cf): out.append(pd.read_parquet(cf)); continue
    sh=int(os.path.basename(f)[1:4]); torch.manual_seed(1000*(mode!='real')+sh); rg=np.random.default_rng(5000+sh); loc=[]
    ids,X=load_cut(f); t=T.loc[ids]; fo=pix(t.ra.values,t.dec.values,4)%3; mir=(rg.random(len(ids))<.5) if mode!='real' else np.zeros(len(ids),bool)
    for k in range(3):
        j=np.where(fo==k)[0]
        for i in range(0,len(j),256):
            q=j[i:i+256]; x=prep(torch.from_numpy(X[q]).to(dev)); mm=torch.from_numpy(mir[q]).to(dev); x=torch.where(mm[:,None,None,None],x.flip(-1),x); P=[]
            with torch.no_grad(), torch.autocast('cuda',dtype=torch.bfloat16):
                for src in (x,x.flip(-1)):
                    a=0
                    for r in range(4):
                        ang=(torch.rand(len(q),device=dev)+r)*1.5707963; a=a+torch.softmax(nets[k](warp(src,ang).contiguous(memory_format=torch.channels_last)).float(),1)/4
                    P.append(a)
                if i==0 and k==0: w=warp(x,torch.zeros(len(q),device=dev)); a=torch.softmax(nets[k](w),1); b=torch.softmax(nets[k](w.flip(-1)),1); eq=max(eq,float((a[:,0]-b[:,1]).abs().max()))
            loc.append(pd.DataFrame(np.c_[P[0].cpu().numpy()[:,:2],P[1].cpu().numpy()[:,:2]],columns=['cw','ccw','fcw','fccw']).assign(dr8_id=ids[q],fold=k,mir=mir[q]))
    c=pd.concat(loc); c.to_parquet(cf); out.append(c)
d=pd.concat(out); d.to_parquet(R(f'SEALED_scores_{mode}.parquet')); print(f'scored {len(d)} in {time.time()-t0:.0f}s; max |p_cw(I)-p_ccw(flip I)| at equal angle = {eq:.2e}')
