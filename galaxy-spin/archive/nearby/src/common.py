import os, numpy as np
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); FAKE=bool(os.environ.get('SPIN_FAKE'))   # dry-run mode: every winding sign is replaced by a coin toss
BULK=os.environ.get('SPIN_BULK',os.path.join(ROOT,'bulk'))      # downloads, cutouts, network weights, full label table: kept outside this folder
D=lambda *p: os.path.join(BULK,'data',*p)
def R(*p):
    b=os.path.join(BULK if p[0].startswith(('SEALED','spin_fold','scores','labelled_spirals')) else ROOT,'results')
    if FAKE and not p[-1].startswith(('SEALED','prereg','spin_fold','validation','leakage')): b=os.path.join(ROOT,'results','dryrun'); os.makedirs(b,exist_ok=True)
    return os.path.join(b,*p)
def F(*p): os.makedirs(os.path.join(ROOT,'figures','dryrun' if FAKE else ''),exist_ok=True); return os.path.join(ROOT,'figures','dryrun' if FAKE else '',*p)
def load_cut(f):
    z=np.load(f); ids=z['ids']
    if 'ims' in z.files: return ids,z['ims']
    import io; from PIL import Image; j,o=z['jpg'].tobytes(),z['off']; return ids,np.stack([np.asarray(Image.open(io.BytesIO(j[o[i]:o[i+1]]))) for i in range(len(ids))])
