"""Oxygen and hydrogen light around every hot star in the NSNS pictures (51.5 arcsec pixels, stars taken out), against 16 places around it and against random places."""
import numpy as np,pandas as pd,healpy as hp,os; from concurrent.futures import ProcessPoolExecutor; from scipy.ndimage import median_filter,gaussian_filter as G; from neb import *; from wsheet import grid; from who import H,S
T={}
def load(k,n):
    if (k,n) not in T:
        f=f'tiles/{k}/3_{n}.npy'; a=np.load(f) if os.path.exists(f) else np.zeros(0); 
        if a.size:                                            # stars out: what stands out of a 7-pixel median becomes the median
            ok=np.isfinite(a); b=np.where(ok,a,np.nanmedian(a)); m=median_filter(b,7); d=b-m; s=1.4826*np.median(abs(d[ok]))+1e-6; b=np.where(abs(d)>3.5*s,m,b); a=np.where(ok,b,np.nan).astype('f4')
        T[k,n]=a if a.size else None
        if len(T)>260: T.pop(next(iter(T)))
    return T[k,n]
N=141; HALF=62.; dd=np.linspace(-HALF,HALF,N); XX,YY=np.meshgrid(-dd,dd[::-1]); RR=np.hypot(XX,YY)
def cutout(k,ra,de):
    R,D=grid(ra,de,HALF,N); t,x,y=sky2pix(3,R.ravel(),D.ravel()); o=np.full(t.size,np.nan,'f4')
    for n in np.unique(t):
        A=load(k,int(n))
        if A is not None: q=t==n; o[q]=A[np.clip(y[q],0,511).astype(int),np.clip(x[q],0,511).astype(int)]
    return o.reshape(N,N)
AP={r:RR<r for r in (4,7,11)}; AN={r:(RR>1.8*r)&(RR<3.2*r) for r in (4,7,11)}
OFFS=[(d*np.sin(a),d*np.cos(a)) for d in (30.,) for a in np.radians(np.arange(0,360,30))]
def meas(a,cx=0.,cy=0.):
    out=[]
    r0=np.hypot(XX-cx,YY-cy)
    for r in (4,7,11):
        i=a[r0<r]; o=a[(r0>1.8*r)&(r0<2.7*r)]; i=i[np.isfinite(i)]; o=o[np.isfinite(o)]; out.append(i.mean()-np.median(o) if len(i)>.7*(r0<r).sum() and len(o)>.6*((r0>1.8*r)&(r0<2.7*r)).sum() else np.nan)
    return out
def one(q):
    i,ra,de=q; res=[i]
    for k in ('oiii','ha'):
        a=cutout(k,ra,de)
        if np.isfinite(a).mean()<.6: return res+[np.nan]*12
        c=meas(a); s=np.array([meas(a,x,y) for x,y in OFFS]); res+=c+list(1.4826*np.nanmedian(abs(s-np.nanmedian(s,0)),0))
    return res
if __name__=='__main__':
    A=pd.concat([H.assign(name=H.WDJname.str.strip(),kind='WD',T=pd.to_numeric(H.TeffH),g=pd.to_numeric(H.Gmag))[['name','ra','dec','kind','T','g','plx']],S.assign(name=S.Name.str.strip(),kind=S.SpClass.str.strip(),T=np.nan,g=np.nan)[['name','ra','dec','kind','T','g','plx']]],ignore_index=True); A=A[A.dec>-20].reset_index(drop=True)
    rng=np.random.default_rng(5); R=A.sample(5000,random_state=1,replace=False)[['ra','dec']].reset_index(drop=True); th=rng.uniform(0,2*np.pi,len(R)); R['dec']=np.clip(R.dec+3*np.cos(th),-20,88); R['ra']=(R.ra+3*np.sin(th)/np.cos(np.radians(R.dec)))%360; R['kind']='random'; R['name']='random'
    A=pd.concat([A,R],ignore_index=True); A['b']=hp.Rotator(coord=['C','G'])(A.ra.values,A.dec.values,lonlat=True)[1]; A=A[abs(A.b)>8].reset_index(drop=True); t,_,_=sky2pix(3,A.ra.values,A.dec.values); o=np.argsort(t); print(len(A),flush=True)
    with ProcessPoolExecutor(2) as x: R_=list(x.map(one,[(i,A.ra[i],A.dec[i]) for i in o],chunksize=300))
    B=pd.DataFrame(R_,columns=['i']+[f'{p}{k}{r}' for k in ('o','h') for p in ('','e') for r in (4,7,11)]).set_index('i').sort_index(); A=A.join(B); A.to_pickle('hotpic.pkl'); print('done')
