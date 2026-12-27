"""Mean spectrum of a glow: light left over in the spectra inside, minus the same farther out."""
import numpy as np, spec
from scipy.ndimage import median_filter
GRID=np.exp(np.arange(np.log(3650.),np.log(6950.),1e-4))        # 30 km/s steps
def resid(w,f,iv,z=None):                                     # take out the object: running median, 121 pixels wide
    ok=iv>0
    if ok.sum()<500: return None
    g=np.where(ok,f,np.interp(w,w[ok],f[ok])); c=median_filter(g,121 if len(w)<5000 else 151); return g-c,np.where(ok,1/(1/np.maximum(iv,1e-12)+(.04*c)**2),0.)   # 4 percent of the object's own light counts as unknown: lines of stars and galaxies
def stack(sel_in,sel_out,ra,de,r,nmax=(250,350),seed=1,skip=.12):
    """sel_in, sel_out: functions of (east arcmin, north arcmin) that say which spectra belong to the glow and which to the comparison"""
    T=spec.targets(ra,de,r); rng=np.random.default_rng(seed); A,B=[],[]
    for t,q in T:
        x=((q["ra"]-ra+180)%360-180)*np.cos(np.radians(de))*60; y=(q["dec"]-de)*60
        if sel_in(x,y): A.append(q)
        elif sel_out(x,y): B.append(q)
    n=(len(A),len(B)); A=[A[i] for i in rng.permutation(len(A))[:nmax[0]]]; B=[B[i] for i in rng.permutation(len(B))[:nmax[1]]]; S=spec.get(A+B); out=[]
    for side in (A,B):
        F,V=[],[]
        for q in side:
            s=S.get(q["sparcl_id"])
            if s is None: continue
            w=np.asarray(s["wavelength"],float); R=resid(w,np.asarray(s["flux"],float),np.asarray(s["ivar"],float))
            if R is None: continue
            a=spec.fib(q); F.append(np.interp(GRID,w,R[0],left=np.nan,right=np.nan)/a); V.append(np.interp(GRID,w,R[1],left=0,right=0)*a*a)
        F,V=np.array(F),np.array(V); V=np.where(np.isfinite(F),V,0); F=np.nan_to_num(F); e0=np.nanmedian(np.where(V>0,1/np.sqrt(np.maximum(V,1e-12)),np.nan),0); W=np.where(V>0,1/(1/np.maximum(V,1e-12)+.3*e0**2),0.)
        for _ in range(4): m=(F*W).sum(0)/np.maximum(W.sum(0),1e-12); z=(F-m)*np.sqrt(np.where(V>0,V,0)); s=np.maximum(1.,1.4826*np.median(abs(z),0)); W=np.where(abs(z)>4*s,0.,W)
        m=(F*W).sum(0)/np.maximum(W.sum(0),1e-12); e=np.sqrt((W**2*(F-m)**2).sum(0))/np.maximum(W.sum(0),1e-12); out.append((m,e,len(F)))
    (a,ea,na),(b,eb,nb)=out; return a-b,np.hypot(ea,eb),(na,nb),n
def grand(M):                                                 # mean of several glows; M: list of (difference, error, number inside)
    D,W=[],[]
    for d,e,n in M: ok=(e>0)&np.isfinite(d); med=np.median(e[ok]); w=np.where(ok,1/np.maximum(e,.5*med)**2,0); D.append(np.where(ok,d,0)); W.append(w/np.median(w[ok])*np.sqrt(n))
    D,W=np.array(D),np.array(W); return (D*W).sum(0)/W.sum(0)
