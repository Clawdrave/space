"""Score every cutout in every band, and its mirror image at independent rotations. Output is SEALED: this script prints counts and mirror errors only, never a direction or a CW/CCW count.
Each band is scored alone: 3 networks x 12 rotations x 3 brightness stretches."""
import glob, time, numpy as np, pandas as pd
from net import *
dev='cuda'; nets=[]
for k in range(3): m=Net().to(dev); m.load_state_dict(torch.load(D(f'net{k}.pt'),map_location=dev)); nets.append(m.eval())
g=torch.Generator(dev).manual_seed(11); ST=(1.5,4.,10.)
@torch.no_grad()
def score(x):
    """x: n,1,128,128, 1 = bright central level. returns p_cw,p_ccw,p_other"""
    n=len(x); P=torch.zeros(n,3,device=dev); x=norm(x)
    for s in ST:
        y=norm(torch.asinh(s*x.clamp(-.3,8))/np.arcsinh(s))
        for r in range(4): a=torch.rand(n,device=dev,generator=g)*.5236+r*1.5708; w=warp(y,a); P+=sum(torch.softmax(f(w).float(),1) for f in nets)
    return P/(len(ST)*4*len(nets))
def run(f,out):
    t=time.time(); z=np.load(f); im=ims(z); n=len(im); R_=[]
    for i in range(0,n,256): x=torch.from_numpy(im[i:i+256].astype(np.float32)).to(dev)[:,None]; R_.append(torch.cat([score(x),score(x.flip(-1))],1).cpu().numpy())
    R_=np.concatenate(R_) if R_ else np.zeros((0,6)); o=pd.DataFrame(R_,columns=['cw','ccw','oth','mcw','mccw','moth']); o.insert(0,'idx',z['idx']); o['zf']=z['zf']; o['det']=float(z['det']); o.to_parquet(out); q=o.cw/(o.cw+o.ccw); qm=o.mcw/(o.mcw+o.mccw); print(os.path.basename(f),n,'covered',int((o.zf<.02).sum()),'| mean |q(I)+q(mirror)-1| = %.4f'%(q+qm-1).abs().mean(),'| spiral-like P>.5: %d'%((1-o.oth)>.5).sum(),'%.0fs'%(time.time()-t),flush=True)
if __name__=='__main__':
    os.makedirs(D('SEALED'),exist_ok=True)
    for f in sorted(glob.glob(D('cut','*.npz'))+glob.glob(D('cw','*.npz'))):
        o=D('SEALED',('CW-' if os.sep+'cw'+os.sep in f else '')+os.path.basename(f)[:-4]+'.parquet')
        if 'tmp' in f or os.path.exists(o): continue
        run(f,o)
    print('SCORE DONE')
