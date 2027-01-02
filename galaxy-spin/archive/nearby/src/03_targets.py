"""Target list: face-on spiral candidates (parity-blind morphology cuts) + every GZ1-labelled galaxy (training)."""
import pandas as pd, numpy as np
from scipy.spatial import cKDTree
from common import *
d=pd.read_parquet(D('gzdesi','gzdesi_slim.parquet'))
d=d.rename(columns={'smooth-or-featured_featured-or-disk_fraction':'featured','smooth-or-featured_artifact_fraction':'artifact',
 'disk-edge-on_no_fraction':'faceon','has-spiral-arms_yes_fraction':'spiral','merging_none_fraction':'nomerge','spiral-winding_tight_fraction':'tight','spiral-winding_loose_fraction':'loose','spiral-arm-count_2_fraction':'arms2'})
d['cand']=(d.featured>.35)&(d.faceon>.6)&(d.spiral>.4)&(d.artifact<.35)
v=lambda ra,dec: np.c_[np.cos(np.radians(dec))*np.cos(np.radians(ra)),np.cos(np.radians(dec))*np.sin(np.radians(ra)),np.sin(np.radians(dec))]
g=pd.read_csv(D('jia2023','reduced_gz1.csv'),usecols=['ra','dec','n_vote'])      # votes themselves are read only by the trainer
dist,ix=cKDTree(v(d.ra,d.dec)).query(v(g.ra,g.dec)); ok=dist<np.radians(1.5/3600)
d['gz1_row']=-1; d.iloc[ix[ok],d.columns.get_loc('gz1_row')]=np.where(ok)[0]
t=d[d.cand|(d.gz1_row>=0)].copy(); t.to_parquet(D('targets.parquet'))
print('candidates',d.cand.sum(),'GZ1 matched',ok.sum(),'of',len(g),'both',(t.cand&(t.gz1_row>=0)).sum(),'total',len(t))
