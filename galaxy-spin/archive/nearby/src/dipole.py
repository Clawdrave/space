import numpy as np
from astropy_healpix import HEALPix
from scipy import stats
def vec(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def radec(v): v=np.asarray(v); return np.degrees(np.arctan2(v[...,1],v[...,0]))%360, np.degrees(np.arcsin(np.clip(v[...,2]/np.linalg.norm(v,axis=-1),-1,1)))
def gal(ra,dec):
    from astropy.coordinates import SkyCoord; import astropy.units as u
    c=SkyCoord(ra*u.deg,dec*u.deg).galactic; return c.l.deg,c.b.deg
def eq(l,b):
    from astropy.coordinates import SkyCoord; import astropy.units as u
    c=SkyCoord(l*u.deg,b*u.deg,frame='galactic').icrs; return c.ra.deg,c.dec.deg
def pix(ra,dec,nside):
    import astropy.units as u
    return HEALPix(nside=nside,order='ring').lonlat_to_healpix(np.asarray(ra)*u.deg,np.asarray(dec)*u.deg)
class Fit:
    """Footprint-aware monopole+dipole fit of spins on HEALPix pixels. sc=sigma_cell adds variance that flattens dense strips."""
    def __init__(s,ra,dec,nside=16,sc=0.,mono=True,njk=4):
        p=pix(ra,dec,nside); s.up,s.ix=np.unique(p,return_inverse=True); s.N=np.bincount(s.ix).astype(float); n=vec(ra,dec)
        C=np.stack([np.bincount(s.ix,n[:,k])/s.N for k in range(3)],1)           # mean galaxy direction in the pixel
        s.X=np.c_[np.ones(len(s.N)),C] if mono else C; s.mono=mono; s.w=1/(1/s.N+sc**2); s.sc=sc
        s.M=np.linalg.inv((s.X*s.w[:,None]).T@s.X); s.P=s.M@(s.X*s.w[:,None]).T   # beta = P @ y
        s.cov=s.P@np.diag(1/s.N)@s.P.T/4                                          # null covariance in A units (beta/2)
        cv=C/np.linalg.norm(C,axis=1)[:,None]; r,d=radec(cv); q=pix(r,d,njk); s.cell=np.unique(q,return_inverse=True)[1]; s.ncell=s.cell.max()+1
    def y(s,spin): return np.bincount(s.ix,spin)/s.N
    def beta(s,y): return (s.P@y)/2                                               # (m, Ax, Ay, Az)
    def solve(s,spin):
        b=s.beta(s.y(spin)); v=b[-3:]; return dict(m=b[0] if s.mono else 0.,v=v,A=np.linalg.norm(v),chi2=float(v@np.linalg.solve(s.cov[-3:,-3:],v)))
    def mocks(s,n=10000,seed=0,p=None):
        rg=np.random.default_rng(seed); N=s.N.astype(int); pr=.5 if p is None else p
        y=2*rg.binomial(N,pr,size=(n,len(N)))/s.N-1; return (y@s.P.T)/2
    def resample(s,spin,nb=2000,seed=1):
        """delete-one jackknife and block bootstrap over sky cells; returns covariances of (m,)A-vector"""
        y=s.y(spin); W=s.w; X=s.X; k=X.shape[1]
        H=np.stack([(X[s.cell==c]*W[s.cell==c,None]).T@X[s.cell==c] for c in range(s.ncell)]); G=np.stack([(X[s.cell==c]*W[s.cell==c,None]).T@y[s.cell==c] for c in range(s.ncell)])
        Ht,Gt=H.sum(0),G.sum(0); J=np.stack([np.linalg.solve(Ht-H[c],Gt-G[c]) for c in range(s.ncell)])/2; n=s.ncell
        cj=(n-1)/n*(J-J.mean(0)).T@(J-J.mean(0)); rg=np.random.default_rng(seed); K=rg.multinomial(n,np.ones(n)/n,size=nb)
        B=np.linalg.solve(np.einsum('bc,cij->bij',K,H),np.einsum('bc,ci->bi',K,G)[...,None])[...,0]/2
        return cj,np.cov(B.T),J,B
def upper(v,C,cl=.95,Amax=.3,nA=3000,nd=3000,seed=3):
    """Bayesian upper limit on A: flat prior in A, isotropic axis, Gaussian likelihood for the vector."""
    rg=np.random.default_rng(seed); u=rg.normal(size=(nd,3)); u/=np.linalg.norm(u,axis=1)[:,None]; Ci=np.linalg.inv(C)
    Am=min(Amax,np.linalg.norm(v)+12*np.sqrt(np.linalg.eigvalsh(C).max())); A=np.linspace(0,Am,nA); a=np.einsum('ni,ij,nj->n',u,Ci,u); b=u@Ci@v
    L=np.exp(-.5*(A[:,None]**2*a-2*A[:,None]*b)-0).mean(1) if (b.max()*Am)<600 else np.exp(-.5*(A[:,None]**2*a-2*A[:,None]*b)-b.max()**2/a.min()/2).mean(1)
    c=np.cumsum(L); c/=c[-1]; return A[np.searchsorted(c,cl)]
def sig(p): return stats.norm.isf(p/2)
def analyse(ra,dec,spin,nside=16,nmock=10000,sc=0.,seed=0,boot=True):
    import common
    if common.FAKE: spin=np.abs(spin)*np.random.default_rng(len(spin)).choice([-1.,1.],len(spin))
    f=Fit(ra,dec,nside,sc); r=f.solve(spin); mk=f.mocks(nmock,seed); Am=np.linalg.norm(mk[:,1:],axis=1); c2=np.einsum('ni,ij,nj->n',mk[:,1:],np.linalg.inv(f.cov[1:,1:]),mk[:,1:])
    R,Dd=radec(r['v']); l,b=gal(R,Dd); u=r['v']/r['A']
    o=dict(N=len(ra),ncw=int((spin>0).sum()),nccw=int((spin<0).sum()),m=r['m'],sm=np.sqrt(f.cov[0,0]),A=r['A'],v=r['v'].tolist(),ra=float(R),dec=float(Dd),l=float(l),b=float(b),
      pA=(1+(Am>=r['A']).sum())/(nmock+1),pchi=(1+(c2>=r['chi2']).sum())/(nmock+1),chi2=r['chi2'],A_null=float(np.median(Am)),A_lo=float(np.percentile(Am,2.5)),A_hi=float(np.percentile(Am,97.5)),sA=float(np.sqrt(u@f.cov[1:,1:]@u)))
    C=f.cov[1:,1:]
    if boot:
        cj,cb,J,B=f.resample(spin); o['sjk']=float(np.sqrt(u@cj[1:,1:]@u)); o['sbs']=float(np.sqrt(u@cb[1:,1:]@u)); o['smjk']=float(np.sqrt(cj[0,0]))
        ang=np.degrees(np.arccos(np.clip((B[:,1:]@u)/np.linalg.norm(B[:,1:],axis=1),-1,1))); o['axis68']=float(np.percentile(ang,68))
        w,V=np.linalg.eigh(C); infl=max(1,np.trace(cj[1:,1:])/np.trace(C)); C=C*infl; o['infl']=float(infl)
    o['A95']=float(upper(r['v'],C)); return o
