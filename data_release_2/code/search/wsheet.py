"""Contact sheet for large glows: each in seven pictures, with what is known near it."""
import numpy as np,pandas as pd,healpy as hp,threading; from concurrent.futures import ThreadPoolExecutor; from PIL import Image,ImageDraw,ImageFont; from scipy.ndimage import gaussian_filter as G,median_filter; from find2 import *; from group import vec
FT=ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',11); KS=('fuv','nuv','w4','d12','oiii','ha','sii'); KN=None
def grid(ra,de,half,n):
    dd=np.linspace(-half,half,n)/60; X,Y=np.meshgrid(-dd,dd[::-1]); D=np.radians(de); r=np.radians(np.hypot(X,Y)); a=np.arctan2(X,Y); d2=np.arcsin(np.clip(np.sin(D)*np.cos(r)+np.cos(D)*np.sin(r)*np.cos(a),-1,1)); r2=np.radians(ra)+np.arctan2(np.sin(a)*np.sin(r)*np.cos(D),np.cos(r)-np.sin(D)*np.sin(d2)); return np.degrees(r2)%360,np.degrees(d2)
def cut(k,ra,de,half,n=128):
    px=2*half*60/n; o=3 if os.environ.get('OFF') else int(np.clip(np.round(np.log2(58.6323*3600/512/px)),3,5)); R,D=grid(ra,de,half,n); 
    if k=='sha': R,D=(q for q in hp.Rotator(coord=['C','G'])(R.ravel(),D.ravel(),lonlat=True)); R=R.reshape(n,n)%360; D=D.reshape(n,n)
    t,x,y=sky2pix(o,R.ravel(),D.ravel()); out=None
    for m in np.unique(t):
        T=get(k,int(m),o)
        if T is None: continue
        if out is None: out=np.full((t.size,)+T.shape[2:],np.nan,'f4')
        q=t==m; out[q]=T[np.clip(y[q],0,511).astype(int),np.clip(x[q],0,511).astype(int)]
    return None if out is None else out.reshape((n,n)+out.shape[1:])
def show(k,a,px=128):
    if a is None: return Image.new('RGB',(px,px),(30,30,46))
    if k=='ls':
        ok=a[...,3]>0
        if ok.sum()<200: return Image.new('RGB',(px,px),(30,30,46))
        b=np.nan_to_num(a[...,:3]-np.median(a[...,:3][ok],0)); return Image.fromarray(np.clip(40+G(b,(.6,.6,0))*3.2,0,255).astype('u1'))
    ok=np.isfinite(a)&((a!=0) if k in('fuv','nuv') else True)
    if ok.sum()<200: return Image.new('RGB',(px,px),(30,30,46))
    m=np.median(a[ok]); b=np.where(ok,a,m); f=median_filter(b,5); d=b-f; s=1.4826*np.median(abs(d[ok]-np.median(d[ok])))+1e-9; b=np.where(d>6*s,f,b); b=G(b,1.2); lo,hi=np.percentile(b[ok],(4,99.3)); im=np.clip((b-lo)/max(hi-lo,1e-9),0,1)**.8*235+15
    im=np.where(ok,im,0); return Image.fromarray(im.astype('u1')).convert('RGB')
def near(ra,de,rad):
    global KN
    if KN is None:
        K=pd.read_csv('cat/known.csv'); O=pd.read_csv('cat/others.csv'); O['kind']='other'; KN=pd.concat([K[(K.kind!='gal')|(K.r>1.5)],O],ignore_index=True); KN['V']=list(vec(KN.ra.values,KN.dec.values))
    d=np.degrees(np.arccos(np.clip(np.stack(KN.V.values)@vec(np.array([ra]),np.array([de]))[0],-1,1)))*60; q=KN[(d<rad+KN.r.fillna(0).values)].copy(); q['d']=d[(d<rad+KN.r.fillna(0).values)]; q['k']=q.d/np.maximum(q.r.fillna(0),3); return q.sort_values('k')
def sheet(S,f,cols=2,px=128,ks=KS,half=None):
    n=len(S); rows=-(-n//cols); w=len(ks)*(px+2)+8; h=px+30; I=Image.new('RGB',(cols*w,rows*h),(12,12,16)); d=ImageDraw.Draw(I); J=[(i,j,k) for i in range(n) for j,k in enumerate(ks)]; S=S.reset_index(drop=True); H=[half or float(np.clip(5*c.s*51.5/60,12,100)) for _,c in S.iterrows()]
    def one(q): i,j,k=q; c=S.loc[i]; k='sha' if (k=='ha' and c.dec<-22) else k; return i,j,k,show(k,cut(k,c.ra,c.dec,H[i],px),px)
    with ThreadPoolExecutor(6) as x: R=list(x.map(one,J))
    for i,j,k,im in R: X,Y=(i//rows)*w,(i%rows)*h; I.paste(im,(X+j*(px+2)+2,Y+28))
    g=hp.Rotator(coord=['C','G'])
    for i,c in S.iterrows():
        X,Y=(i//rows)*w,(i%rows)*h; q=near(c.ra,c.dec,H[i]*.7); l,b=g(c.ra,c.dec,lonlat=True); d.text((X+3,Y+1),f"{c.get('id',i)}  {c.ra:.3f} {c.dec:+.3f}  l{l%360:.1f} b{b:+.1f}  {2*H[i]:.0f}' wide  s{c.s*51.5/60:.0f}' {c.ch} {c.sn:.1f}  p{c.p:.3f}",font=FT,fill=(255,230,120)); d.text((X+3,Y+14),' | '.join(f"{a} {k} {x:.0f}'/{r:.0f}'" for a,k,x,r in zip(q.name[:4],q.kind,q.d,q.r))[:125] or 'nothing known',font=FT,fill=(150,190,255))
    I.save(f); return f
