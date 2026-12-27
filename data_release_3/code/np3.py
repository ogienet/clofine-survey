"""Pictures of glows from the NSNS survey (DR0.2, Stefan Ziegenbalg): oxygen teal, hydrogen red, sulfur gold; stars taken out by a running median."""
import os,sys,time,numpy as np,requests,healpy as hp; from concurrent.futures import ThreadPoolExecutor
from scipy.ndimage import median_filter,gaussian_filter as G,binary_dilation,zoom; from PIL import Image,ImageDraw,ImageFont
B='https://alasky.cds.unistra.fr/simg.de/simg.de_P_NSNS_DR0_2_'; H=os.path.dirname(os.path.abspath(__file__)); K=dict(oiii='oiii',ha='halpha',sii='sii'); W=512
import matplotlib; FT=ImageFont.truetype(os.path.dirname(matplotlib.__file__)+'/mpl-data/fonts/ttf/DejaVuSans.ttf',13)
def sky2pix(order,ra,de):                                     # tile, column, row of a place in a HiPS tile of 512 x 512 pixels
    p=hp.ang2pix(2**(order+9),ra,de,nest=True,lonlat=True); n=p>>18; s=p&((1<<18)-1); x=np.zeros_like(s); y=np.zeros_like(s)
    for b in range(9): x|=((s>>(2*b))&1)<<b; y|=((s>>(2*b+1))&1)<<b
    return n,y,511-x
def tile(k,o,n):
    os.makedirs(f'{H}/tiles',exist_ok=True); f=f'{H}/tiles/{k}_{o}_{n}.npy'
    if os.path.exists(f): a=np.load(f); return a if a.size else None
    a=np.zeros(0,'f4')
    for t in range(4):
        try:
            r=requests.get(f'{B}{K[k]}/Norder{o}/Dir{n//10000*10000}/Npix{n}.fits',timeout=60)
            if r.status_code==404: break
            r.raise_for_status(); d=r.content; h=0
            while b'END'+b' '*77 not in d[h:h+2880]: h+=2880
            hd={c[:8].strip():c[10:].split(b'/')[0].strip() for c in (d[i:i+80] for i in range(0,h+2880,80))}; bp=int(hd[b'BITPIX']); a=np.frombuffer(d[h+2880:h+2880+W*W*abs(bp)//8],{-32:'>f4',16:'>i2',-64:'>f8',32:'>i4'}[bp]).reshape(W,W).astype('f4')
            if bp==32: a=np.where(a<-2e9,np.nan,a)
            if b'BSCALE' in hd: a=a*float(hd[b'BSCALE'])+float(hd.get(b'BZERO',0))
            break
        except Exception as e: time.sleep(2*(t+1))
    np.save(f,a); return a if a.size else None
def cut(k,ra,de,half,n,o=None):                               # n x n pixels, half width in arcmin, north up, east left
    px=2*half*60/n; o=o or int(np.clip(np.ceil(np.log2(58.6323*3600/512/px)-.2),3,6)); dd=(np.arange(n)-(n-1)/2)*px/3600; X,Y=np.meshgrid(-dd,dd[::-1]); D=np.radians(de); r=np.radians(np.hypot(X,Y)); a=np.arctan2(X,Y)
    d2=np.arcsin(np.clip(np.sin(D)*np.cos(r)+np.cos(D)*np.sin(r)*np.cos(a),-1,1)); r2=np.radians(ra)+np.arctan2(np.sin(a)*np.sin(r)*np.cos(D),np.cos(r)-np.sin(D)*np.sin(d2)); t,x,y=sky2pix(o,(np.degrees(r2)%360).ravel(),np.degrees(d2).ravel()); u=np.unique(t)
    with ThreadPoolExecutor(4) as p: T=dict(zip(u,p.map(lambda m:tile(k,o,int(m)),u)))
    out=np.full(t.size,np.nan,'f4')
    for m in u:
        if T[m] is None: continue
        q=t==m; out[q]=T[m][np.clip(np.round(y[q]).astype(int),0,511),np.clip(np.round(x[q]).astype(int),0,511)]
    return out.reshape(n,n)
def clean(a,m=11,k=3.):                                       # take out stars and dark spots
    ok=np.isfinite(a); b=np.where(ok,a,np.nanmedian(a)) if ok.any() else a; M=median_filter(b,m); d=b-M; s=1.4826*np.median(abs(d[ok]))+1e-6; bad=binary_dilation((d>k*s)|(d<-4*s),iterations=1); return np.where(bad|~ok,M,b)
def layer(k,ra,de,half,n,sm,m=11):
    a=cut(k,ra,de,half,n)
    if not np.isfinite(a).any(): return None
    return G(clean(a,m),sm)
def comp(ra,de,half,n=520,sm=1.4,hi=(None,None,None),use=('oiii','ha','sii'),lo=30,top=99.7,m=11):
    im=np.zeros((n,n,3)); info={}
    for k,c,h,mn in zip(('oiii','ha','sii'),((.08,.95,.85),(1.,.16,.12),(.85,.62,.10)),hi,(.35,1.2,.8)):
        if k not in use: continue
        a=layer(k,ra,de,half,n,sm,m)
        if a is None: continue
        q=np.percentile(a,lo); t=h or max(np.percentile(a,top)-q,mn); info[k]=(round(float(q),2),round(float(t),2)); im+=np.clip((a-q)/t,0,1.25)[...,None]**1.1*np.array(c)*(.55 if k=='sii' else .95 if k=='oiii' else .8)
    im=1-np.exp(-1.3*(im+.015)); return Image.fromarray((np.clip(im,0,1)*255).astype('u1')),info
def sheet(L,f,n=420,cols=3,**kw):
    r=-(-len(L)//cols); S=Image.new('RGB',(cols*(n+4),r*(n+20)),(12,12,16)); d=ImageDraw.Draw(S)
    for i,l in enumerate(L):
        im,info=comp(l[1],l[2],l[3]/2,n,**(l[4] if len(l)>4 else kw)); X,Y=(i%cols)*(n+4),(i//cols)*(n+20); S.paste(im,(X,Y+18)); d.text((X+3,Y+1),f"{l[0]}  {l[1]:.2f} {l[2]:+.2f}  {l[3]:.0f}'  {info}"[:78],font=FT,fill=(255,230,120))
    S.save(f,quality=88); return S.size
