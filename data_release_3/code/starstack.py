
"""Oxygen light around each hot star from the summed spectra of other targets: inside 7 and 15 arcmin, minus 32 to 58 arcmin away. More sensitive than the rings of spec.py, because light of the object itself counts as unknown to 4 percent."""
import os,sys,json,time,numpy as np; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
from stack import GRID,resid,lines,spec
FIB=lambda q:1.77 if q["data_release"].startswith("DESI") else 3.14 if q["data_release"].startswith("BOSS") else 7.07
def add(F,V):
    e0=np.nanmedian(np.where(V>0,1/np.sqrt(np.maximum(V,1e-12)),np.nan),0); W=np.where(V>0,1/(1/np.maximum(V,1e-12)+.3*e0**2),0.)
    for _ in range(4): m=(F*W).sum(0)/np.maximum(W.sum(0),1e-12); z=(F-m)*np.sqrt(np.where(V>0,V,0)); s=np.maximum(1.,1.4826*np.median(abs(z),0)); W=np.where(abs(z)>4*s,0.,W)
    m=(F*W).sum(0)/np.maximum(W.sum(0),1e-12); return m,np.sqrt((W**2*(F-m)**2).sum(0))/np.maximum(W.sum(0),1e-12)
def star(r,nin=260,nout=260,seed=1):
    T=spec.targets(r["ra"],r["dec"],58); rng=np.random.default_rng(seed); A7=[(t,q) for t,q in T if .12<t<7]; A15=[(t,q) for t,q in T if 7<=t<15]; B=[(t,q) for t,q in T if t>32]; o=dict(name=r["name"],ra=r["ra"],dec=r["dec"],cls=r["cls"],teff=r["teff"],plx=r["plx"],m=(len(A7),len(A15),len(B)))
    if len(A7)+len(A15)<25 or len(B)<60: return o
    pick=lambda L,n:[L[i] for i in rng.permutation(len(L))[:n]]; A7=pick(A7,120); A=A7+pick(A15,max(60,nin-len(A7))); B=pick(B,nout); S=spec.get([q for t,q in A+B]); M=[]
    for side in (A,B):
        F,V,t_=[],[],[]
        for t,q in side:
            s=S.get(q["sparcl_id"])
            if s is None: continue
            w=np.asarray(s["wavelength"],float); R=resid(w,np.asarray(s["flux"],float),np.asarray(s["ivar"],float))
            if R is None: continue
            a=FIB(q); F.append(np.interp(GRID,w,R[0],left=np.nan,right=np.nan)/a); V.append(np.interp(GRID,w,R[1],left=0,right=0)*a*a); t_.append(t)
        F,V=np.array(F),np.array(V); V=np.where(np.isfinite(F),V,0); M.append((np.nan_to_num(F),V,np.array(t_)))
    b,eb=add(M[1][0],M[1][1]); F,V,t=M[0]; o["n"]=(int((t<7).sum()),len(t),len(M[1][2]))
    for k,m in (("r7",t<7),("r15",t<15)):
        if m.sum()<10: continue
        a,ea=add(F[m],V[m]); R,_,_=lines(a-b,np.hypot(ea,eb),sig=55.,v0=0.); o[k]={l:[float(x) for x in v] for l,v in R.items()}
        try: Q,v0,sg=lines(a-b,np.hypot(ea,eb)); o[k]["free"]=[float(v0),float(sg),*[float(x) for x in Q["[O III] 5008"]],*[float(x) for x in Q["[O III] 4960"]]]
        except Exception: pass
    return o
def safe(r):
    for i in range(4):
        try: return star(r)
        except Exception as e: err=repr(e)[:120]; time.sleep(60*2**i)
    return dict(name=r["name"],err=err)
def run(L,f,workers=6,limit=1e9):
    from multiprocessing import get_context
    t0=time.time(); done={json.loads(l)["name"] for l in open(f)} if os.path.exists(f) else set(); L=[r for r in L if r["name"] not in done]; print(len(L),"to do",flush=True); g=open(f,"a")
    with get_context("spawn").Pool(workers) as p:
        for i,o in enumerate(p.imap_unordered(safe,L)):
            if "err" in o: print("failed",o["name"],flush=True); continue
            g.write(json.dumps(o)+"\n"); g.flush()
            if (i+1)%50==0: print(time.strftime("%H:%M",time.gmtime()),i+1,round(time.time()-t0),"s",flush=True)
            if time.time()-t0>limit: p.terminate(); break
