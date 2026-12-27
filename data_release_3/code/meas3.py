"""Brightness of a glow in three lines (NSNS DR0.2 pictures): mean inside an ellipse minus the median of a ring around it. Stars are taken out by a running median narrower than the glow. Error: the scatter of the same measurement on empty places nearby."""
import sys,json,os
from np3 import *
from numpy.random import default_rng
def ell(X,Y,a,b,pa): t=np.radians(pa); u=X*np.sin(t)+Y*np.cos(t); v=X*np.cos(t)-Y*np.sin(t); return np.hypot(u/a,v/b)
def one(k,ra,de,a,b,pa):
    px=.15 if b<1.3 else .2 if b<2.5 else .3 if b<4 else .5 if b<8 else .8; h=2.3*max(a,b)+2; n=int(2*h/px); c=cut(k,ra,de,h,n)
    if np.isfinite(c).mean()<.8: return None
    m=int(np.clip(.8*b/px,5,11))|1; c=clean(c,m); dd=(np.arange(n)-(n-1)/2)*px; X,Y=np.meshgrid(-dd,dd[::-1]); e=ell(X,Y,a,b,pa); i=e<1; o=(e>1.35)&(e<2.1); bg=np.median(c[o]); g=G(c,max(.8/px,.6)); return float(np.mean(c[i])-bg),float(np.percentile(g[i],97)-bg)
def meas(ra,de,a,b,pa,n=20,seed=1):
    R=default_rng(seed); out={}; P=[]
    for _ in range(n): d,t=R.uniform(max(.7,5*max(a,b)/60),max(2.2,9*max(a,b)/60)),R.uniform(0,2*np.pi); y=de+d*np.cos(t); P.append((ra+d*np.sin(t)/np.cos(np.radians(y)),y))
    for k in ('oiii','ha','sii'):
        v=one(k,ra,de,a,b,pa)
        if v is None: out[k]=None; continue
        with ThreadPoolExecutor(3) as p: E=[x for x in p.map(lambda q:one(k,q[0],q[1],a,b,pa),P) if x]
        E=np.array(E); s=1.4826*np.median(abs(E[:,0]-np.median(E[:,0]))); sp=1.4826*np.median(abs(E[:,1]-np.median(E[:,1]))); out[k]=(round(v[0],3),round(float(s),3),round(v[1],2),round(float(sp),2),round(float(np.median(E[:,1])),2))
    return out
S=json.load(open('shapes.json')); part=int(sys.argv[1]); f=f'meas3_{part}.json'; R=json.load(open(f)) if os.path.exists(f) else {}
for i,(k,v) in enumerate(S.items()):
    if i%2!=part or (k in R and R[k]['shape']==list(v)): continue
    try: r=meas(*v)
    except Exception as e: print(k,repr(e)[:120],flush=True); continue
    R[k]=dict(shape=list(v),**r); json.dump(R,open(f,'w')); print(k,v,{a:(b[:3],round(b[0]/max(b[1],.01),1)) if b else None for a,b in r.items()},flush=True)
