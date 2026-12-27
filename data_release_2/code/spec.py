"""Do public spectra of other targets show the glow, too? DESI and SDSS took light from thousands of small spots on the sky. Where gas glows, its lines are left over in the spectra of whatever stood there.
glow(ra,dec,r) compares the spectra within r arcmin with those farther out. rings(ra,dec) does it ring by ring. pts(ra,dec,r) lists every spectrum near a place with the light left over in each line.
Needs numpy and sparclclient (pip install sparclclient)."""
import time, numpy as np
from sparcl.client import SparclClient
C=None; LINES=dict(O3=5008.24,O3b=4960.30,Hb=4862.69,Ha=6564.61,N2=6585.27,S2a=6718.29,S2b=6732.67); DR=['DESI-DR1','DESI-EDR','BOSS-DR17','SDSS-DR17']   # wavelengths in vacuum
RAY=dict(O3=7.42e-18,O3b=7.49e-18,Hb=7.64e-18,Ha=5.66e-18,N2=5.64e-18,S2a=5.53e-18,S2b=5.52e-18)   # erg/s/cm2/arcsec2 of one rayleigh
fib=lambda q:1.77 if q['data_release'].startswith('DESI') else 3.14 if q['data_release'].startswith('BOSS') else 7.07   # sky area of a fibre in square arcseconds
def cl():
    global C
    if C is None: C=SparclClient(connect_timeout=20,read_timeout=180,announcement=False)
    return C
def targets(ra,de,r):
    d=r/60; a=d/np.cos(np.radians(de)); out=[]
    for lo,hi in ([(ra-a,ra+a)] if 0<=ra-a and ra+a<360 else [((ra-a)%360,360.),(0.,(ra+a)%360)]):
        f=cl().find(outfields=['sparcl_id','ra','dec','spectype','redshift','data_release'],constraints=dict(ra=[lo,hi],dec=[de-d,de+d],data_release=DR),limit=30000); out+=f.records
    s=[]
    for q in out:
        x=(q['ra']-ra+180)%360-180; t=60*np.hypot(x*np.cos(np.radians(de)),q['dec']-de)
        if t<=r: s.append((t,q))
    return sorted(s,key=lambda v:v[0])
def measure(w,f,iv,l0,half=45.,core=2.6):                     # light left over in the line, in 1e-17 erg/s/cm2, and its error
    m=(abs(w-l0)<half)&(iv>0)
    if m.sum()<40 or abs(w[m]-l0).min()>1.5: return None
    x,y,v=w[m]-l0,f[m],iv[m]; u=abs(x)>6; k=u.copy()
    for _ in range(4):
        if k.sum()<25: return None
        c=np.polyfit(x[k]/half,y[k],2,w=np.sqrt(v[k])); z=(y-np.polyval(c,x/half))*np.sqrt(v); s=max(1.,1.4826*np.median(abs(z[k]))); k=u&(abs(z)<4*s)
    g=np.exp(-.5*(x/1.1)**2); q=abs(x)<5; r=y-np.polyval(c,x/half); den=(g[q]**2*v[q]).sum()
    if den<=0: return None
    a=(g[q]*r[q]*v[q]).sum()/den; return a*1.1*np.sqrt(2*np.pi),s*1.1*np.sqrt(2*np.pi)/np.sqrt(den)
def get(rec):
    out=[]; ids=[q['sparcl_id'] for q in rec]
    for i in range(0,len(ids),200):
        for t in range(3):
            try: out+=cl().retrieve(ids[i:i+200],include=['sparcl_id','flux','ivar','wavelength'],limit=200).records; break
            except Exception: time.sleep(3)
    return {q['sparcl_id']:q for q in out}
def light(s,q,l):                                             # one spectrum, one line: rayleighs and error
    m=measure(np.asarray(s['wavelength'],float),np.asarray(s['flux'],float),np.asarray(s['ivar'],float),LINES[l]); return (m[0]*1e-17/fib(q)/RAY[l],m[1]*1e-17/fib(q)/RAY[l]) if m else None
def wmean(z):                                                 # weighted mean without the wild ones; error from the scatter
    if len(z)<3: return None
    k=np.ones(len(z),bool); e0=np.median(z[:,1])**2*.1
    for _ in range(5):
        w=1/(z[k,1]**2+e0); mu=(z[k,0]*w).sum()/w.sum(); t=(z[:,0]-mu)/z[:,1]; s=max(1.,1.4826*np.median(abs(t[k]-np.median(t[k])))); k=abs(t)<3.5*s
        if k.sum()<3: return None
    w=1/(z[k,1]**2+e0); mu=(z[k,0]*w).sum()/w.sum(); return mu,np.sqrt((w**2*(z[k,0]-mu)**2).sum())/w.sum(),int(k.sum())
def glow(ra,de,r,rin=0.,out=(1.6,4.),nmax=(300,500),seed=1,lines=('O3','O3b','Ha','N2')):
    T=targets(ra,de,min(out[1]*r,75)); rng=np.random.default_rng(seed); A=[q for t,q in T if rin<=t<=r]; B=[q for t,q in T if t>=out[0]*r]
    if len(A)>nmax[0]: A=[A[i] for i in rng.permutation(len(A))[:nmax[0]]]
    if len(B)>nmax[1]: B=[B[i] for i in rng.permutation(len(B))[:nmax[1]]]
    R=dict(n=len(A),nout=len(B))
    if len(A)<3 or len(B)<10: return R
    S=get(A+B)
    for l in lines:
        a,b=[np.array([v for v in (light(S[q['sparcl_id']],q,l) for q in side if q['sparcl_id'] in S) if v]).reshape(-1,2) for side in (A,B)]
        p,q=(wmean(a),wmean(b)) if len(a)>=3 and len(b)>=10 else (None,None)
        if p and q: e=float(np.hypot(p[1],q[1])); R[l]=(round(p[0]-q[0],2),round(e,2),round((p[0]-q[0])/e,1),p[2],q[2])
    return R
EDGES=(0,3,6,10,15,22,40)
def rings(ra,de,edges=EDGES,cap=(60,110,110,110,90,130),lines=('O3','O3b','Ha','N2','Hb','S2a'),seed=1):
    T=targets(ra,de,edges[-1]); rng=np.random.default_rng(seed); G=[]
    for a,b,c in zip(edges[:-1],edges[1:],cap):
        L=[(t,q) for t,q in T if a<=t<b and t>.12]            # not the star itself
        if len(L)>c: L=[L[i] for i in rng.permutation(len(L))[:c]]
        G.append(L)
    n=[len(g) for g in G]; R=dict(n=n)
    if sum(n[:3])<8 or n[-1]<20: return R
    S=get([q for g in G for t,q in g])
    for l in lines:
        V=[np.array([v for v in (light(S[q['sparcl_id']],q,l) for t,q in g if q['sparcl_id'] in S) if v]).reshape(-1,2) for g in G]; ref=wmean(V[-1])
        if ref is None: continue
        P=[wmean(v) for v in V]; R[l]=[None if p is None else (round(p[0]-ref[0],3),round(p[1],3)) for p in P]
        for nm,k in (('6',2),('15',4)):
            m=wmean(np.concatenate(V[:k]))
            if m: e=float(np.hypot(m[1],ref[1])); R[f'{l}_{nm}']=(round(m[0]-ref[0],3),round(e,3),round((m[0]-ref[0])/e,2),m[2])
    return R
def pts(ra,de,r=40.,cap=700,lines=('O3','O3b','Ha','N2','Hb','S2a'),seed=1):
    """every spectrum near a place: ra, dec, survey, then for each line the light left over and its error, in rayleighs"""
    T=targets(ra,de,r); rng=np.random.default_rng(seed); L=[(t,q) for t,q in T if t>.12]
    if len(L)>cap:                                            # all of the inner ones, a share of the outer ones
        a=[x for x in L if x[0]<r*.5]; b=[x for x in L if x[0]>=r*.5]; a=a if len(a)<cap*.7 else [a[i] for i in rng.permutation(len(a))[:int(cap*.7)]]; b=[b[i] for i in rng.permutation(len(b))[:cap-len(a)]]; L=a+b
    S=get([q for t,q in L]); out=[]
    for t,q in L:
        s=S.get(q['sparcl_id'])
        if s is None: continue
        v=[round(q['ra'],5),round(q['dec'],5),q['data_release'][:4]]
        for l in lines: m=light(s,q,l); v+=[round(m[0],3),round(m[1],3)] if m else [None,None]
        out.append(v)
    return out
