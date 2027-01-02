"""Follow-up tests 1-3 with the original Ganalyzer functions. 'prep' cuts the galaxies, 'validate' = test 1 (directions hidden when choosing the rule), 'main' = tests 2 and 3."""
import importlib, json, pickle, numpy as np, pandas as pd
from scipy import stats; from scipy.spatial import cKDTree
from gan import *; from common import *
I=importlib.import_module('14_gan_images'); STR=json.load(open(R('followup_stretch.json'))) if os.path.exists(R('followup_stretch.json')) else None; GB=I.GB
def xyz(ra,dec): a,b=np.radians(ra),np.radians(dec); return np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],1)
def greycut(M,x,y,h): c=I.crop(M,x,y,h); return grey(I.stretch(c,STR).clip(0,255)),float((c[h//2:-(h//2),h//2:-(h//2)]==0).any(-1).mean())      # empty share of the central half
V_=os.environ.get('GAN_VARIANT',''); S_='_'+V_ if V_ else ''; LAB={'longest arm':rule_paper,'all arms together':rule_pooled,'3 to 1':rule_3to1} if SINGLE else {'2011 code':rule_code,'2025 wording':rule_paper}
def views(t): return [analyse(view(t[0],*v),None if t[1] is None else view(t[1],*v)) for v in VIEWS]
if __name__=='__main__':
    w=sys.argv[1]
    if w=='prep':
        M=I.load(); s=pd.read_csv(R('jwst_spin_labels_plan_cut.csv')); s=s[s.field=='GOODS-S'].reset_index(drop=True); s['kind']='spiral'; p=pd.read_csv(os.path.join(GB,'paper_tables.csv')); q=pd.read_csv(R('published_list_check.csv')).set_index('n'); p=p[p.t.isin(['ccwtab','cwtab','bccwtab','bcwtab'])]; C_=pd.read_parquet(D('cat','published.parquet')).set_index('n')
        miss=set(range(1,346))-set(p.n); p=pd.concat([p,pd.DataFrame([dict(t='cwtab',n=n,ra=q.ra[n],dec=q.dec[n]) for n in miss])]).sort_values('n'); print('read from my earlier copy of the table:',miss)
        p['tab']=p.t.map(dict(ccwtab=1,cwtab=2,bccwtab=3,bcwtab=4)); p['paper']=p.tab.map({1:-1,2:1,3:-1,4:1}); p['r50']=C_.r50.reindex(p.n).values; p['kind']='listed'
        a=pd.read_parquet(D('cat','all.parquet')); a=a[a.mosaic.str.startswith('gds')&(a.mag_auto<24.5)&(a.r50>.2)&(a.ba>.45)&a.ra.between(53.0,53.24)&a.dec.between(-27.93,-27.71)][['ra','dec','r50','mag_auto','ba']].copy(); a['kind']='cat'
        d=pd.concat([s,p,a],ignore_index=True); d['x'],d['y']=I.xy(d.ra.values,d.dec.values); d['h']=np.clip(4.5*d.r50.fillna(.5)/.03,40,220).astype(int); inb=d.x.between(0,I.NX)&d.y.between(0,I.NY); print('inside the frame',inb.groupby(d.kind).sum().to_dict(),'of',d.groupby('kind').size().to_dict())
        r=many(lambda t:greycut(M,*t),list(zip(d.x.where(inb,-9e3),d.y.where(inb,-9e3),d.h))); d['empty']=[v[1] for v in r]; d['cov']=d['empty']<.03; print('covered in all three bands',d.groupby('kind')['cov'].sum().to_dict()); d.to_parquet(os.path.join(GB,'gal.parquet')); pickle.dump([v[0] if c else None for v,c in zip(r,d['cov'])],open(os.path.join(GB,'gal.pkl'),'wb'))
    else:
        d=pd.read_parquet(os.path.join(GB,'gal.parquet')); G=pickle.load(open(os.path.join(GB,'gal.pkl'),'rb')); T_=json.load(open(os.path.join(GB,'field_otsu.json')))['T']; P=d[d.kind=='listed']; main=P[P.n<=263]; tree=lambda e: cKDTree(xyz(e.ra.values,e.dec.values)); rad=lambda a: np.radians(a/3600)
        near=lambda e,t,a: t.query(xyz(e.ra.values,e.dec.values))[0]<rad(a); thr={'own threshold':lambda g:None,'field threshold':lambda g:(g>T_).astype(np.uint8)}; O={}
        if w=='validate':
            c=d[(d.kind=='cat')&d['cov']]; c=c[~near(c,tree(P),1.)]; L_=main[main['cov']]; print(f'listed galaxies with images {len(L_)}, other catalogue galaxies {len(c)}'); best=None
            for tn,tf in thr.items():
                a=many(lambda i:analyse(G[i],tf(G[i])),L_.index); b=many(lambda i:analyse(G[i],tf(G[i])),c.index)
                for rn,rf in LAB.items():
                    la=np.array([rf(o) for o in a]); lb=np.array([rf(o) for o in b]); r,f=np.mean(la!=0),np.mean(lb!=0); print(f'{rn:13s} {tn:16s} labels {r:.2f} of listed, {f:.2f} of other galaxies, difference {r-f:.2f}; large enough to be analysed {np.mean([o.found==1 for o in a]):.2f} / {np.mean([o.found==1 for o in b]):.2f}')
                    O[f'{rn}|{tn}']=dict(listed=float(r),other=float(f)); best=max(best or (-9,),(r-f,rn,tn,la,lb),key=lambda t:t[0])
            _,rn,tn,la,lb=best; O['main']=[rn,tn]; json.dump(O,open(R(f'followup_rule{S_}.json'),'w'),indent=1); print('MAIN RULE (chosen with directions hidden):',rn,',',tn)
            for tn2,tf in thr.items():
                a=many(lambda i:analyse(G[i],tf(G[i])),L_.index)
                for rn2,rf in LAB.items(): la=np.array([rf(o) for o in a]); k=la!=0; t=L_.paper.values; print(f'   direction agrees with the paper: {rn2}, {tn2}: {(la==t)[k].sum()} of {k.sum()} = {(la==t)[k].mean():.3f}; labelled share of paper CW {k[t>0].mean():.2f}, CCW {k[t<0].mean():.2f}'); O[f'{rn2}|{tn2}'].update(agree=int((la==t)[k].sum()),n=int(k.sum()))
            json.dump(O,open(R(f'followup_rule{S_}.json'),'w'),indent=1)
        if w=='main':
            rn0,tn0=json.load(open(R(f'followup_rule{"_v2025" if SINGLE else ""}.json')))['main']; s=d[(d.kind=='spiral')]; rg=np.random.default_rng(1); shown=np.array([1]*4+[-1]*4)
            def report(nm,A,t,save=True):
                ap=t[:,None]*shown; ok=(A==ap); cw=(ok&(ap>0)).sum(1); cc=(ok&(ap<0)).sum(1); b=cw.sum()/cc.sum(); k=rg.integers(0,len(t),(4000,len(t))); B=cw[k].sum(1)/cc[k].sum(1); lo,hi=np.percentile(B,[2.5,97.5]); dff=cw-cc; z=rg.choice([-1,1],(4000,len(t)))@dff; p=(np.sum(abs(z)>=abs(dff.sum()))+1)/4001; sh=lambda v:100*v/(1+v)
                one=lambda v:(ok[:,v][t>0].mean(),ok[:,v][t<0].mean()); a0,a1=one(0),one(4); wrong=((A==-ap)).sum()/max((A!=0).sum(),1)
                print(f'{nm}: n={len(t)}  found CW when shown CW {cw.sum()/4/len(t):.3f}, CCW when shown CCW {cc.sum()/4/len(t):.3f}; b={b:.3f} [{lo:.3f}, {hi:.3f}], p={p:.3f}; 50/50 sky would read {sh(b):.1f}% CW [{sh(lo):.1f}, {sh(hi):.1f}]; wrong way {100*wrong:.1f}%; exact inverse {np.mean(A[:,0]==-A[:,4]):.3f}')
                print(f'      real sky: finds {100*a0[0]:.0f}% of CW and {100*a0[1]:.0f}% of CCW galaxies | mirrored sky: the same CW galaxies (now CCW) {100*a1[0]:.0f}%, the same CCW galaxies (now CW) {100*a1[1]:.0f}%')
                O[nm]=dict(n=len(t),b=b,lo=lo,hi=hi,p=p,share=[sh(b),sh(lo),sh(hi)],real=a0,mirror=a1,wrong=float(wrong),inverse=float(np.mean(A[:,0]==-A[:,4])),ncw=int((t>0).sum()),nccw=int((t<0).sum()))
            for cutn,q in (('clear spirals',s[s.primary_cut&s['cov']]),('clear spirals, plan cut',s[s['cov']])):
                for tn,tf in thr.items():
                    V=many(views,[(G[i],tf(G[i])) for i in q.index])
                    for rn,rf in LAB.items(): report(('MAIN ' if (rn,tn)==(rn0,tn0) else '')+f'{cutn} | {rn} | {tn}',np.array([[rf(o) for o in r] for r in V]),q.spin.values)
            json.dump(O,open(R(f"followup_mirror{S_}.json"),'w'),indent=1,default=float)
        if w=='two':       # all 324 with the two-band cutouts of the main study (F200W + F277W), because part of the field has no three-colour JADES image
            rn0,_=json.load(open(R(f'followup_rule{"_v2025" if SINGLE else ""}.json')))['main']; s=pd.read_csv(R('jwst_spin_labels.csv')); s=s[s.field=='GOODS-S']; a=pd.read_parquet(D('cat','all.parquet')); IM={}
            for m in s.mosaic.unique():
                e=s[s.mosaic==m]; c=a[a.mosaic==m]; j=c.index.values[cKDTree(xyz(c.ra.values,c.dec.values)).query(xyz(e.ra.values,e.dec.values))[1]]; acc=0
                for b in ('f200w','f277w'): z=np.load(D('cut',f'{m}-{b}.npz')); pos=pd.Series(range(len(z['idx'])),index=z['idx']).reindex(j).values.astype(int); acc=acc+ims(z)[pos]/2
                for i,v in zip(e.index,acc): IM[i]=np.floor(255*np.clip(np.arcsinh(6*np.clip(v,0,None))/np.arcsinh(6),0,1)).astype(np.float32)
            globals()['rg']=np.random.default_rng(1); pickle.dump((s,[IM[i] for i in s.index]),open(os.path.join(GB,f'two{S_}.pkl'),'wb')); V=many(views,[(IM[i],None) for i in s.index]); pickle.dump({rn:np.array([[rf(o) for o in r] for r in V]) for rn,rf in LAB.items()},open(os.path.join(GB,f'two_labels{S_}.pkl'),'wb')); print('two-band labels saved',len(s))
