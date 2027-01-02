import torch, torch.nn as nn, torch.nn.functional as F
class B(nn.Module):
    def __init__(s,i,o,st):
        super().__init__(); s.a=nn.Conv2d(i,o,3,st,1,bias=False); s.b=nn.BatchNorm2d(o); s.c=nn.Conv2d(o,o,3,1,1,bias=False); s.d=nn.BatchNorm2d(o); nn.init.zeros_(s.d.weight)
        s.k=nn.Identity() if (st==1 and i==o) else nn.Sequential(nn.AvgPool2d(st) if st>1 else nn.Identity(),nn.Conv2d(i,o,1,bias=False),nn.BatchNorm2d(o))
    def forward(s,x): return F.relu(s.k(x)+s.d(s.c(F.relu(s.b(s.a(x))))))
class Spin(nn.Module):
    """logits (CW, CCW, other). CCW logit of an image IS the CW logit of its mirror; 'other' is the mirror average.
    Hence p_cw(I) == p_ccw(flip I) for any weights: zero handedness bias by construction."""
    def __init__(s,w=(32,64,128,256),n=2):
        super().__init__(); L=[nn.Conv2d(3,w[0],5,2,2,bias=False),nn.BatchNorm2d(w[0]),nn.ReLU()]; i=w[0]
        for k,o in enumerate(w):
            for j in range(n): L.append(B(i,o,2 if (j==0 and k>0) else 1)); i=o
        s.f=nn.Sequential(*L); s.h=nn.Sequential(nn.Dropout(.3),nn.Linear(i,2))
    def g(s,x): return s.h(s.f(x).mean((2,3)))
    def forward(s,x):
        a,b=s.g(torch.cat([x,x.flip(-1)])).float().chunk(2); return torch.stack([a[:,0],b[:,0],(a[:,1]+b[:,1])/2],1)
NT,NR,WR=144,64,16
def warp(x,ang,scale=None,dx=None):
    """Log-polar resampling about the galaxy centre: rows = log radius, columns = position angle (wrap-padded).
    Spiral arms become slanted lines, rotation = cyclic column shift, mirror image = exact column reversal (flip(-1))."""
    n=len(x); d=x.device; k=torch.ones(n,device=d) if scale is None else scale; o=torch.zeros(n,2,device=d) if dx is None else dx
    th=(torch.arange(-WR,NT+WR,device=d)+.5)*(2*torch.pi/NT); r=torch.exp(torch.linspace(-2.9,-.03,NR,device=d))
    a=ang[:,None,None]+th[None,None]; R=r[None,:,None]*k[:,None,None]
    g=torch.stack([R*torch.cos(a)+o[:,0,None,None],-R*torch.sin(a)+o[:,1,None,None]],-1)
    return F.grid_sample(x,g,mode='bilinear',padding_mode='zeros',align_corners=False)
def prep(u8): return u8.permute(0,3,1,2).float()/255.
