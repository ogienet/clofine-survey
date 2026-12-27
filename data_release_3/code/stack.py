"""Mean spectrum of a glow: light left over in the spectra inside, minus the same farther out. spec.py is the one of Data Release 2."""
import os,sys,numpy as np; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","data_release_2","code")); import spec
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
    n=(len(A),len(B)); A=[A[i] for i in rng.permutation(len(A))[:nmax[0]]]; B=[B[i] for i in rng.permutation(len(B))[:nmax[1]]]; S=spec.get(A+B); fib=lambda q:1.77 if q["data_release"].startswith("DESI") else 3.14 if q["data_release"].startswith("BOSS") else 7.07; out=[]
    for side in (A,B):
        F,V=[],[]
        for q in side:
            s=S.get(q["sparcl_id"])
            if s is None: continue
            w=np.asarray(s["wavelength"],float); R=resid(w,np.asarray(s["flux"],float),np.asarray(s["ivar"],float))
            if R is None: continue
            a=fib(q); F.append(np.interp(GRID,w,R[0],left=np.nan,right=np.nan)/a); V.append(np.interp(GRID,w,R[1],left=0,right=0)*a*a)
        F,V=np.array(F),np.array(V); V=np.where(np.isfinite(F),V,0); F=np.nan_to_num(F); e0=np.nanmedian(np.where(V>0,1/np.sqrt(np.maximum(V,1e-12)),np.nan),0); W=np.where(V>0,1/(1/np.maximum(V,1e-12)+.3*e0**2),0.)
        for _ in range(4): m=(F*W).sum(0)/np.maximum(W.sum(0),1e-12); z=(F-m)*np.sqrt(np.where(V>0,V,0)); s=np.maximum(1.,1.4826*np.median(abs(z),0)); W=np.where(abs(z)>4*s,0.,W)
        m=(F*W).sum(0)/np.maximum(W.sum(0),1e-12); e=np.sqrt((W**2*(F-m)**2).sum(0))/np.maximum(W.sum(0),1e-12); out.append((m,e,len(F)))
    (a,ea,na),(b,eb,nb)=out; return a-b,np.hypot(ea,eb),(na,nb),n
LN={"[O II] 3728":3728.8,"[Ne III] 3870":3869.86,"H-gamma":4341.68,"[O III] 4364":4364.44,"He II 4687":4687.02,"H-beta":4862.68,"[O III] 4960":4960.30,"[O III] 5008":5008.24,"[N II] 6550":6549.85,"H-alpha":6564.61,"[N II] 6585":6585.27,"[S II] 6718":6718.29,"[S II] 6733":6732.67}   # wavelengths in vacuum
def lines(d,e,sig=None,v0=0.):                                # fit each line: width and speed from the oxygen line, height free
    from scipy.optimize import curve_fit; c=299792.458; res={}
    def fit(l0,free):
        v=c*np.log(GRID/l0); m=abs(v)<1500; x,y,s=v[m],d[m],np.maximum(e[m],1e-6); u=(abs(x)>400); y=y-np.average(y[u],weights=1/s[u]**2); sc=max(1.,1.4826*np.median(abs(y[u]/s[u]))); s=s*sc
        if free: g=lambda x,a,v,w:a*np.exp(-.5*((x-v)/w)**2); p,q=curve_fit(g,x,y,p0=(max(y[abs(x)<150].max(),1e-3),0,75),sigma=s,absolute_sigma=True,bounds=((-9,-250,40),(99,250,160))); return p,np.sqrt(np.diag(q))
        t=np.exp(-.5*((x-v0)/sig)**2); den=(t*t/s**2).sum(); a=(t*y/s**2).sum()/den; return a,1/np.sqrt(den)
    ry=lambda l0:1e6/4/np.pi*6.62607e-27*2.99792458e18/l0*2.350443e-11   # one rayleigh in erg/s/cm2/arcsec2
    if sig is None: p,q=fit(LN["[O III] 5008"],True); res["speed"]=(round(p[1],1),round(q[1],1)); res["width"]=(round(p[2],1),round(q[2],1)); v0,sig=p[1],p[2]
    for n,l0 in LN.items(): a,ea=fit(l0,False); k=sig*np.sqrt(2*np.pi)/c*l0*1e-17/ry(l0); res[n]=(round(a*k,3),round(ea*k,3),round(a/ea,1))
    return res,v0,sig
