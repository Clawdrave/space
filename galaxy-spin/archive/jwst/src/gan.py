"""Python face of the original Ganalyzer functions. Direction: +1 = clockwise (Z-wise arms, as in the 2025 paper's list), -1 = counterclockwise."""
import ctypes as C, numpy as np, os, threading
from common import D
from concurrent.futures import ThreadPoolExecutor
class Out(C.Structure): _fields_=[(k,C.c_int) for k in 'found pixels spiral zone narms npeaks sizeL size2'.split()]+[(k,C.c_double) for k in 'radius round slopeL seL slope2 se2 cx cy'.split()]+[('plus',C.c_int),('minus',C.c_int),('isobj',C.c_int),('pooled',C.c_double)]
SINGLE=int(os.environ.get('GAN_VARIANT','').startswith('v2025'))      # 2025 version: one wide ring
GAN=os.environ.get('GAN_BULK',os.path.join(os.path.dirname(D('x')),'..','ganalyzer')); L=C.CDLL(os.path.abspath(os.path.join(GAN,'build',os.environ.get('GAN_VARIANT',''),'gan.dll')))
L.analyse.argtypes=[C.c_void_p,C.c_void_p,C.c_int,C.c_int,C.c_int,C.c_int,C.POINTER(Out)]
def grey(rgb): return (.2989*np.floor(rgb[...,0])+.5870*np.floor(rgb[...,1])+.1140*np.floor(rgb[...,2])).astype(np.float32)     # library formula on 8-bit channels
def analyse(g,mask=None,minpix=400):
    g=np.ascontiguousarray(g,np.float32); o=Out(); m=None if mask is None else np.ascontiguousarray(mask,np.uint8); L.analyse(g.ctypes.data,None if m is None else m.ctypes.data,g.shape[1],g.shape[0],minpix,SINGLE,C.byref(o)); return o
def rule_code(o):
    """2011 public code: its own IsSpiral test; direction = slope of the longest arm"""
    return 0 if (o.found!=1 or not o.isobj or not o.spiral or o.narms<1) else (1 if o.slopeL<0 else -1)
def rule_paper(o):
    """as worded in the 2025 paper: at least 30 arm peaks and |slope| of at least 0.35"""
    return 0 if (o.found!=1 or o.narms<1 or o.npeaks<30 or abs(o.slopeL)<.35) else (1 if o.slopeL<0 else -1)
def rule_pooled(o):
    """2025 wording, regression through all arm pieces together"""
    return 0 if (o.found!=1 or o.narms<1 or o.npeaks<30 or abs(o.pooled)<.35) else (1 if o.pooled<0 else -1)
def rule_3to1(o):
    """at least 30 arm peaks, and three times as many bending one way as the other (wording of other papers by the same author)"""
    a,b=o.minus,o.plus; return 0 if (o.found!=1 or a+b<30 or max(a,b)<3*min(a,b)) else (1 if a>b else -1)
VIEWS=[(f,k) for f in (0,1) for k in range(4)]                  # mirrored or not, quarter turns
def view(a,f,k): a=np.rot90(a,k); return a[:,::-1] if f else a
def many(fn,items,w=8):
    with ThreadPoolExecutor(w) as ex: return list(ex.map(fn,items,chunksize=8))
