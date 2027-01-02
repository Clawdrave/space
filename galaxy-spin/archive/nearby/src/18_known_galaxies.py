"""Eye check on famous galaxies. 'fetch': save an unlabelled sheet (N up, E left expected). 'score': network answer, CPU only."""
import sys, io, time, os, json, numpy as np
from PIL import Image, ImageDraw
from common import *
G=[('M51',202.4696,47.1952,720),('M101',210.8024,54.3488,1500),('M74',24.1739,15.7836,620),('M99',184.7067,14.4164,340),('M100',185.7288,15.8223,460),('NGC 1365',53.4015,-36.1404,660),('NGC 1566',65.0016,-54.9378,480),('NGC 1232',47.4394,-20.5793,440),('NGC 1097',41.5794,-30.2749,620)]
P=D('known'); os.makedirs(P,exist_ok=True); f=lambda n: os.path.join(P,n.replace(' ','')+'.jpg')
if sys.argv[1]=='fetch':
    import requests
    for n,ra,dec,fov in G:
        for k in range(5):
            if os.path.exists(f(n)): break
            r=requests.get('https://www.legacysurvey.org/viewer/cutout.jpg',params=dict(ra=ra,dec=dec,layer='ls-dr9',pixscale=round(fov/384,3),size=384),timeout=60,headers={'User-Agent':'generic-python-client'})
            if r.status_code==200: open(f(n),'wb').write(r.content)
            else: print(n,r.status_code); time.sleep(8)
            time.sleep(3)
    S=Image.new('RGB',(5*310,2*335),'white'); d=ImageDraw.Draw(S)
    for i,(n,*_) in enumerate(G):
        if os.path.exists(f(n)): S.paste(Image.open(f(n)).convert('RGB').resize((300,300)),((i%5)*310,(i//5)*335+22)); d.text(((i%5)*310+4,(i//5)*335+5),n,fill='black')
    S.save(os.path.join(P,'sheet.png')); print('ok',[n for n,*_ in G if os.path.exists(f(n))])
else:
    import torch; from model import *; torch.manual_seed(0); nets=[]
    for k in range(3): m=Spin(); m.load_state_dict(torch.load(R(f'spin_fold{k}.pt'),map_location='cpu')); nets.append(m.eval())
    out={}
    for n,*_ in G:
        a=np.asarray(Image.open(f(n)).convert('RGB').resize((128,128),Image.LANCZOS),np.uint8); q=[]
        for im in (a,a[:,::-1].copy()):
            x=prep(torch.from_numpy(im)[None]).repeat(16,1,1,1)
            with torch.no_grad(): p=sum(torch.softmax(m(warp(x,torch.rand(16)*6.2832)),1).mean(0) for m in nets)/3
            q.append(p.numpy())
        v=lambda p:p[0]/(p[0]+p[1]); out[n]=dict(p_cw=float(v(q[0])),p_cw_mirrored=float(v(q[1])),p_spiral=float(q[0][:2].sum())); print(f"{n:9s} {'CW (Z)' if v(q[0])>.5 else 'CCW (S)':8s} p_cw={v(q[0]):.3f}  mirrored p_cw={v(q[1]):.3f}  p_spiral={q[0][:2].sum():.2f}")
    json.dump(out,open(R('known_galaxies.json'),'w'),indent=1)
