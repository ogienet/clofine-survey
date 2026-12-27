"""Ring test for a list of places: the light left over in the lines in rings and in growing circles around each, minus the ring from 42 to 60 arcmin. One JSON line per place, and the mean spectrum of each ring in ringspec/."""
import os,sys,json,time,numpy as np; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); os.chdir(HERE)
from starstack import add,FIB
from stack import GRID,resid,lines,spec
EDGES=(0,5,10,15,20,26,33); OUT=(42,60); OUTF="ringrun.jsonl"; KEY=("[O II] 3728","[Ne III] 3870","H-beta","[O III] 4960","[O III] 5008","H-alpha","[N II] 6585","[S II] 6718","[S II] 6733")
pick=lambda R:{k:[round(float(x),3) for x in R[k]] for k in KEY if k in R}
def one(r,cap=330,seed=3):
    ra,de=r["ra"],r["dec"]; T=spec.targets(ra,de,OUT[1]); rng=np.random.default_rng(seed); G=[[q for t,q in T if a<=t<b and t>.12] for a,b in zip(EDGES[:-1],EDGES[1:])]+[[q for t,q in T if OUT[0]<=t<OUT[1]]]; o=dict(name=r["name"],ra=ra,dec=de,cls=r.get("cls",""),teff=r.get("teff",0),plx=r.get("plx",0),have=[len(L) for L in G])
    if sum(o["have"][:3])<25 or o["have"][-1]<60: return o
    G=[[L[i] for i in rng.permutation(len(L))[:cap if k<6 else 420]] for k,L in enumerate(G)]; S=spec.get([q for L in G for q in L]); M=[]
    for L in G:
        F,V=[],[]
        for q in L:
            s=S.get(q["sparcl_id"])
            if s is None: continue
            w=np.asarray(s["wavelength"],float); R=resid(w,np.asarray(s["flux"],float),np.asarray(s["ivar"],float))
            if R is None: continue
            a=FIB(q); F.append(np.interp(GRID,w,R[0],left=np.nan,right=np.nan)/a); V.append(np.interp(GRID,w,R[1],left=0,right=0)*a*a)
        F,V=np.array(F).reshape(-1,len(GRID)),np.array(V).reshape(-1,len(GRID)); V=np.where(np.isfinite(F),V,0); M.append((np.nan_to_num(F),V))
    b,eb=add(*M[-1]); o["n"]=[len(m[0]) for m in M]; o["ring"]=[]; o["disk"]=[]; keep=[b,eb]
    for i in range(6):
        if len(M[i][0])<8: o["ring"].append(None); keep+=[b*0,b*0]
        else: m,e=add(*M[i]); keep+=[m,e]; o["ring"].append(pick(lines(m-b,np.hypot(e,eb),sig=55.,v0=0.)[0]))
    for i in (1,2,3): # circles of 10, 15 and 20 arcmin, each spectrum with the same weight per area as it comes
        F=np.concatenate([M[k][0] for k in range(i+1)]); V=np.concatenate([M[k][1] for k in range(i+1)])
        m,e=add(F,V); R,_,_=lines(m-b,np.hypot(e,eb),sig=55.,v0=0.); d=pick(R)
        try: Q,v0,sg=lines(m-b,np.hypot(e,eb)); d["free"]=[round(float(v0),1),round(float(sg),1),round(float(Q["speed"][1]),1),*[round(float(x),3) for x in Q["[O III] 5008"]]]
        except Exception: pass
        o["disk"].append(d)
    os.makedirs("ringspec",exist_ok=True); np.savez_compressed("ringspec/"+"".join(c if c.isalnum() or c in "+-." else "_" for c in r["name"])+".npz",m=np.array(keep,"f4")); return o
def safe(r):
    for i in range(4):
        try: return one(r)
        except Exception as e: err=repr(e)[:150]; time.sleep(60*2**i)
    return dict(name=r["name"],err=err)
def run(L,workers=1,limit=1e9,f=OUTF):
    from multiprocessing import get_context
    t0=time.time(); done={json.loads(l)["name"] for l in open(f)} if os.path.exists(f) else set(); L=[r for r in L if r["name"] not in done]; print(len(L),"to do",flush=True)
    with get_context("spawn").Pool(workers) as p:
        for i,o in enumerate(p.imap_unordered(safe,L)):
            if "err" in o: print("failed",o["name"],o["err"][:60],flush=True); continue
            with open(f,"a") as g: g.write(json.dumps(o)+"\n")
            if "ring" in o: print(time.strftime("%H:%M",time.gmtime()),o["name"][:26],o["cls"],o["n"],"5007",[(x["[O III] 5008"][0],x["[O III] 5008"][2]) if x else None for x in o["ring"]],"disk S/N",[d["[O III] 5008"][2] for d in o["disk"]],[d["[O III] 4960"][2] for d in o["disk"]],flush=True)
            if time.time()-t0>limit: p.terminate(); break
