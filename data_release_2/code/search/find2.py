"""Nebula finder, second version. Looks at one HiPS tile in all picture sets at once and lists glows that are no star.
Fine pass: order 5 tiles (1.8 degrees, 12.9 arcsec per pixel). Wide pass: order 3 tiles (7.3 degrees, 51.5 arcsec per pixel)."""
import os,sys,time,threading,numpy as np,healpy as hp; from scipy.ndimage import gaussian_filter as G,median_filter,binary_dilation,maximum_filter
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); from neb import *
B='https://alasky.cds.unistra.fr/'; N=B+'simg.de/simg.de_P_NSNS_DR0_2_'
U=dict(ls=(B+'DESI-legacy-surveys/DR11/CDS_P_DESI-Legacy-Surveys_DR11_color','png'),fuv=(B+'GALEX/GALEXGR6_7_FUV','fits'),nuv=(B+'GALEX/GALEXGR6_7_NUV','fits'),w4=(B+'AllWISE/W4','fits'),w3=(B+'AllWISE/W3','fits'),d12=(B+'WSSA','fits'),oiii=(N+'oiii','fits'),ha=(N+'halpha','fits'),sii=(N+'sii','fits'),sha=(B+'SHASSA-SM','fits'))
T=os.environ.get('TILES',HERE+'/tiles'); loc=threading.local()
def get(k,n,o=5):                                             # one tile, from disk or from CDS; None where a survey has no sky
    import requests; f=f'{T}/{k}/{o}_{n}.npy'
    if os.path.exists(f): a=np.load(f); return a if a.size else None
    if not hasattr(loc,'s'): loc.s=requests.Session()
    u,e=U[k]; a=None
    for t in range(5):
        try:
            r=loc.s.get(f'{u}/Norder{o}/Dir{n//10000*10000}/Npix{n}.{e}',timeout=60)
            if r.status_code==404: break
            r.raise_for_status(); d=r.content
            if e=='png': import io; from PIL import Image; a=np.asarray(Image.open(io.BytesIO(d)).convert('RGBA'))[::-1].astype('u1')
            else:                                             # plain FITS: header blocks of 2880 bytes, then the pixels
                h=0
                while b'END'+b' '*77 not in d[h:h+2880]: h+=2880
                hd={c[:8].strip():c[10:].split(b'/')[0].strip() for c in (d[i:i+80] for i in range(0,h+2880,80))}; bp=int(hd[b'BITPIX']); a=np.frombuffer(d[h+2880:h+2880+W*W*abs(bp)//8],{-32:'>f4',16:'>i2',-64:'>f8',32:'>i4'}[bp]).reshape(W,W).astype('f4')
                if bp==32: a=np.where(a<-2e9,np.nan,a)
                if b'BSCALE' in hd: a=a*float(hd[b'BSCALE'])+float(hd.get(b'BZERO',0))
            break
        except Exception as x: err=x; time.sleep(3*(t+1))
    else: raise RuntimeError(f'{k} {n}: {err}')
    os.makedirs(os.path.dirname(f),exist_ok=True); g=f+f'.{os.getpid()}_{threading.get_ident()}.npy'; np.save(g,(a if a is not None else np.zeros(0)).astype('u1' if e=='png' and a is not None else 'f4')); os.replace(g,f); return a
FINE=('ls','fuv','nuv','w4','w3','d12','oiii','ha'); WIDE=FINE+('sii','sha'); SIG=(2.,4.,8.,16.)
CHAN=('fuv','nuv','w4','w3','oiii','ha','lsb','lsg','lsr','d12','sii','sha'); LEAD=('fuv','w4','oiii','ha','lsb','lsg','sii','sha')
def mad(x): m=np.median(x); return m,1.4826*np.median(np.abs(x-m))
def prep(X,star,k=6.):                                        # weight map: no data, stars and spikes out
    ok=np.isfinite(X)
    if ok.sum()<2000: return None
    X=np.where(ok,X,0.).astype('f4'); m=median_filter(np.where(ok,X,np.median(X[ok])),5); d=X-m; _,s=mad(d[ok]); s=max(s,1e-9)
    bad=binary_dilation(np.abs(d)>k*s,iterations=1); return X,(ok&~bad&~star).astype('f4'),ok
def bin4(a): return a.reshape(W//4,4,W//4,4).mean((1,3))
def dog(X,w,s):                                               # brightness at scale s over its surroundings (3 s)
    q=1
    if s>=8: q=4; X,w=bin4(X*w),bin4(w); s=s/4
    else: X=X*w
    a=G(w,s,mode='constant'); b=G(w,3*s,mode='constant'); n=(a>.35)&(b>.25)
    if n.mean()<.02: return None
    D=np.where(n,G(X,s,mode='constant')/np.maximum(a,1e-3)-G(X,3*s,mode='constant')/np.maximum(b,1e-3),0.); D=np.where(n,D-np.median(D[n]),0.); return D,n,q
def noise(D,n,s,q):                                           # over the whole tile and close by
    s=s/q; _,e=mad(D[n]); e=max(e,1e-9); g=n.astype('f4'); v=np.minimum(D*D,(6*e)**2)
    r=np.sqrt(np.maximum((G(v*g,7*s,mode='constant')*49-G(v*g,2.2*s,mode='constant')*4.84)/np.maximum(G(g,7*s,mode='constant')*49-G(g,2.2*s,mode='constant')*4.84,1e-3),(.6*e)**2)); return D/e,D/r
def undust(D,n,Z,nz):                                         # take out what follows the dust between the stars (12 micron, star-free map)
    g=n&nz
    if g.sum()<500: return D,0.
    y,x=D[g],Z[g]; ey,ex=mad(y)[1]*5,mad(x)[1]*5; q=np.abs(x)>ex*.2; y=np.clip(y[q],-ey,ey); x=np.clip(x[q],-ex,ex); b=float((x*y).sum()/max((x*x).sum(),1e-12)); r=float((x*y).sum()/np.sqrt(max((x*x).sum()*(y*y).sum(),1e-20)))
    return (np.where(n,D-max(b,0)*np.clip(np.where(nz,Z,0),-ex*4,ex*4),0.) if r>.1 else D),r
ST=np.load(HERE+'/cat/stars.npy') if os.path.exists(HERE+'/cat/stars.npy') else np.zeros((0,4)); SV=hp.ang2vec(ST[:,0],ST[:,1],lonlat=True) if len(ST) else np.zeros((0,3))
def stars(n,o):                                               # bright stars and their halos
    c=np.array(hp.pix2vec(2**o,n,nest=True)); m=np.zeros((W,W),bool); px=58.6323/2**o*3600/512; yy,xx=np.mgrid[:W,:W]; lim=8.5 if o>=5 else 5.
    if not len(ST): return m
    for i in np.nonzero((SV@c>np.cos(np.radians(58.6/2**o*.85)))&(ST[:,2]<lim))[0]:
        r=min(20,.8*10**(.15*(8.5-ST[i,2])))*60/px; t,x,y=sky2pix(o,ST[i,0],ST[i,1])
        if t==n: m|=(xx-x)**2+(yy-y)**2<r*r
    return m
def fetch(k,n,o):
    if k!='sha': return get(k,n,o)
    ii=np.arange(W); X,Y=np.meshgrid(ii,ii); ra,de=pix2sky(o,n,X.ravel(),Y.ravel()); gl,gb=hp.Rotator(coord=['C','G'])(ra,de,lonlat=True); t,x,y=sky2pix(o,gl%360,gb); out=np.full(W*W,np.nan,'f4')
    for m in np.unique(t):
        a=get(k,int(m),o)
        if a is not None: q=t==m; out[q]=a[y[q],x[q]]
    out[de>14]=np.nan; return out.reshape(W,W) if np.isfinite(out).sum()>2000 else None
def channels(n,star,o):
    R={k:fetch(k,n,o) for k in (FINE if o>=5 else WIDE)}; C={}
    if R['ls'] is not None:
        a=R['ls'].astype('f4'); ok=a[...,3]>0
        if ok.sum()>2000:
            r,g,b=(a[...,i]-np.median(a[...,i][ok]) for i in range(3)); hot=binary_dilation(ok&(r>14),iterations=1); no=~ok|hot
            C['lsb']=prep(np.where(no,np.nan,np.clip(b-2*np.maximum(r,0),-60,60)),star,8.); C['lsg']=prep(np.where(no,np.nan,np.clip(g-1.5*np.maximum(r,0),-60,60)),star,8.); C['lsr']=prep(np.where(ok,np.clip(r,-60,60),np.nan),star)
    nv=R['nuv']
    for k in ('fuv','nuv','oiii','ha','w3','w4','d12','sii','sha'):
        X=R.get(k)
        if X is None: continue
        if k in ('fuv','nuv') and nv is not None: X=np.where(nv>0,X,np.nan)
        C[k]=prep(X,star)
    return {k:v for k,v in C.items() if v}
def tile(j,cut=5.):
    n,o=j; star=stars(n,o); C=channels(n,star,o); out=[]; near=float(star.mean()); P={}
    for k,(X,w,ok) in C.items():                              # brightest point-like light close by, in noise units, stars included
        y=np.where(ok,X-np.median(X[ok]),0.); y=G(y,.8)-G(y,3.); P[k]=y/max(mad(y[ok])[1],1e-9)
    for s in SIG:
        D={k:dog(X,w,s) for k,(X,w,ok) in C.items()}; D={k:v for k,v in D.items() if v}; E={}
        for k,(d,nn,q) in D.items():
            c=0.
            if k in ('fuv','nuv','w4','lsb','lsg') and 'd12' in D: d,c=undust(d,nn,D['d12'][0],D['d12'][1])
            E[k]=(d,)+noise(d,nn,s,q)+(nn,q,c)
        M={k:maximum_filter(P[k],size=2*int(s*.8+1)+1) for k in P}
        for k in LEAD:
            if k not in E: continue
            d,sn,ln,nn,q,c=E[k]; pk=(sn==maximum_filter(sn,size=int(3*s/q)|1))&(sn>cut)&(ln>2.5)&nn
            for y,x in zip(*np.nonzero(pk)):
                h=int(np.ceil(2.5*s/q)); y0,x0=max(0,y-h),max(0,x-h); c_=np.maximum(d[y0:y+h+1,x0:x+h+1]-.25*d[y,x],0); Y,X=np.mgrid[:c_.shape[0],:c_.shape[1]]; t=c_.sum()+1e-9; my,mx=(c_*Y).sum()/t,(c_*X).sum()/t; cy,cx,co=(c_*(Y-my)**2).sum()/t,(c_*(X-mx)**2).sum()/t,(c_*(Y-my)*(X-mx)).sum()/t; z=np.sqrt((cy-cx)**2/4+co*co); l1,l2=(cy+cx)/2+z,(cy+cx)/2-z; xf,yf=int(min(x*q+q//2,W-1)),int(min(y*q+q//2,W-1))
                rec=dict(tile=n,o=o,ch=k,s=s,x=xf,y=yf,sn=round(float(sn[y,x]),2),ln=round(float(ln[y,x]),2),ar=round(float(np.sqrt(max(l2,0)/max(l1,1e-9))),2),off=round(float(np.hypot(my-(y-y0),mx-(x-x0))/(s/q)),2),star=round(near,3),rd=round(c,2))
                for p in CHAN:
                    if p in E: e=E[p]; rec['d_'+p]=float('%.4g'%e[0][y,x]); rec['s_'+p]=round(float(e[1][y,x]),1); rec['l_'+p]=round(float(e[2][y,x]),1); rec['n_'+p]=int(e[3][y,x]); rec['p_'+p]=round(float(M[p][yf,xf]),1)
                out.append(rec)
    if out:
        ra,de=pix2sky(o,n,[r['x'] for r in out],[r['y'] for r in out])
        for r,a,b in zip(out,np.atleast_1d(ra),np.atleast_1d(de)): r['ra']=round(float(a),5); r['dec']=round(float(b),5)
    return out
