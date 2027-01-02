"""Can the observer's motion make clockwise and counterclockwise discs differ in brightness? Exact special relativity."""
import numpy as np
c=299792.458
def D(u,n): return 1/((1/np.sqrt(1-(u*u).sum(-1)))*(1-(u@n)))
def flux(spin,inc,vo,alpha=-1.,vr=220/c,N=20000):
    ph=(np.arange(N)+.5)*2*np.pi/N; n=np.array([-1.,0,0]); e1=np.array([0,1.,0]); e2=np.array([np.sin(inc),0,np.cos(inc)])
    v=spin*vr*(-np.sin(ph)[:,None]*e1+np.cos(ph)[:,None]*e2); return ((D(v,n)*D(-np.asarray(vo),n))**(3-alpha)).mean()
for name,vo in (('Galactic rotation, transverse 230 km/s',(0,230/c,0)),('CMB motion, 370 km/s radial',(370/c,0,0)),('oblique',(200/c,250/c,185/c))):
    for i in (0,45): print(f'{name}, inclination {i}: CW/CCW flux - 1 = {flux(1,np.radians(i),vo)/flux(-1,np.radians(i),vo)-1:+.1e}')
