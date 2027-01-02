"""Gallery of distant spirals with their measured direction. Run only after unblinding. Chosen by spiral probability within redshift ranges, at most two per field and range; direction plays no part."""
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from sample import *
assert os.path.exists(R('results.json')),'unblind first'
ca,cb=np.arcsinh(2.4),np.arcsinh(64.); un=lambda u: np.sinh(u.astype(np.float32)/255*(ca+cb)-ca)/8
d=table(); d=d[label(d)&(d.src=='DJA')&(d.z>1)&(d.r50>.3)&(d.ba>.55)]; C=pd.read_parquet(D('cat','all.parquet')); pick=[]
for a,b in ((1,1.4),(1.4,1.8),(1.8,2.3),(2.3,20)): t=d[(d.z>a)&(d.z<=b)].sort_values('P',ascending=False); pick.append(t.groupby('field').head(2).head(5).sort_values('z'))
pick=pd.concat(pick); fig,ax=plt.subplots(4,5,figsize=(11,9.6),facecolor='#fcfcfb'); ax=ax.ravel(); [x.axis('off') for x in ax]
for x,r in zip(ax,pick.itertuples()):
    q=C[C.mosaic==r.mosaic]; i=int(np.hypot((q.ra-r.ra)*np.cos(np.radians(r.dec)),q.dec-r.dec).idxmin()); z=np.load(D('cut',r.mosaic+'-f200w.npz')); p=un(z['u8'][np.where(z['idx']==i)[0][0]])[20:108,20:108]; x.imshow(np.arcsinh(6*np.clip(p/np.percentile(p[20:68,20:68],99.3),0,1)),cmap='gray'); x.set_title(f'z = {r.z:.2f}, {r.field}\n{"clockwise" if r.q>.5 else "counterclockwise"}',fontsize=9,color='#0b0b0b')
fig.tight_layout(); fig.savefig(F('distant_spirals.png'),dpi=130); print('shown',len(pick))
