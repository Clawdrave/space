"""One-band, exactly mirror-antisymmetric spin network. p_cw(I)=p_ccw(mirror I) for any weights."""
import torch, torch.nn as nn, importlib.util, os
from common import *
import torch.nn.functional as F   # after common, which has its own F (figure paths)
_s=importlib.util.spec_from_file_location('lowz_model',os.path.join(os.path.dirname(ROOT),'galaxy-spin','src','model.py')); _m=importlib.util.module_from_spec(_s); _s.loader.exec_module(_m); warp=_m.warp
class Net(_m.Spin):
    def __init__(s): super().__init__(); s.f[0]=nn.Conv2d(1,32,5,2,2,bias=False)
def degrade(x,g):
    """x: n,3,128,128 in 0..1 (Legacy colour image). One random band mix, then blur, clumps, noise, stretch to imitate high-z JWST images. Every step is mirror-neutral."""
    n=len(x); d=x.device; r=lambda a,b: torch.rand(n,device=d,generator=g)*(b-a)+a
    w=torch.rand(n,3,device=d,generator=g)**3+1e-3; x=(x*(w/w.sum(1,keepdim=True))[:,:,None,None]).sum(1,keepdim=True)
    yy,xx=torch.meshgrid(torch.arange(128.,device=d),torch.arange(128.,device=d),indexing='ij')
    for _ in range(5):   # compact clumps near the disc
        on=(torch.rand(n,device=d,generator=g)<.25).float(); a=r(0,6.2832); R=r(4,34); s=r(1.2,2.6); cx,cy=63.5+R*torch.cos(a),63.5+R*torch.sin(a)
        x=x+(on*r(.1,.6))[:,None,None,None]*torch.exp(-((xx-cx[:,None,None])**2+(yy-cy[:,None,None])**2)/(2*s[:,None,None]**2))[:,None]
    sg=r(0,2.6); k=torch.arange(-8.,9.,device=d); K=torch.exp(-k[None]**2/(2*(sg[:,None]**2+.05))); K=K/K.sum(1,keepdim=True)
    y=F.conv2d(x.transpose(0,1),K[:,None,None,:],padding=(0,8),groups=n); y=F.conv2d(y,K[:,None,:,None],padding=(8,0),groups=n).transpose(0,1)
    nz=torch.randn(n,1,128,128,device=d,generator=g); c=F.avg_pool2d(nz,3,1,1)*3; m=r(0,1)[:,None,None,None]; y=y+(nz*m+c*(1-m))*r(0,.10)[:,None,None,None]
    return y.clamp(0,1)**r(.55,1.7)[:,None,None,None]
def norm(x):
    """Same scaling for training and JWST images: subtract border level, divide by a bright-pixel level."""
    b=torch.cat([x[...,:6,:].flatten(1),x[...,-6:,:].flatten(1),x[...,:,:6].flatten(1),x[...,:,-6:].flatten(1)],1).median(1).values; x=x-b[:,None,None,None]
    c=x[...,40:88,40:88].flatten(1); t=torch.quantile(c,.97,dim=1).clamp_min(1e-3); return (x/t[:,None,None,None]).clamp(-.3,1.6)
