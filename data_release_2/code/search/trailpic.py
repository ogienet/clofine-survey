"""One-sided glows: oxygen light in a strip that starts at a hot star and runs 14 arcmin in one of 24 directions, against strips beside it and all other directions; the same at random places."""
import numpy as np,pandas as pd; from concurrent.futures import ProcessPoolExecutor; import hotpic as h
h.N=121; h.HALF=40.; dd=np.linspace(-40,40,121); h.XX,h.YY=np.meshgrid(-dd,dd[::-1]); h.RR=np.hypot(h.XX,h.YY); X,Y=h.XX,h.YY
PA=np.radians(np.arange(0,360,15)); M=[]
for a in PA:
    u=X*np.sin(a)+Y*np.cos(a); v=X*np.cos(a)-Y*np.sin(a); M.append(((u>1)&(u<14)&(abs(v)<3.5),((u>1)&(u<14)&(abs(v)>8)&(abs(v)<14))|((u>-14)&(u<-1)&(abs(v)<3.5))|((u>19)&(u<26)&(abs(v)<6))))
def one(q):
    i,ra,de=q; a=h.cutout('oiii',ra,de)
    if np.isfinite(a).mean()<.7: return [i]+[np.nan]*25
    s=1.4826*np.nanmedian(abs(a-np.nanmedian(a))); r=[]
    for m,b in M: r.append(np.nanmean(a[m])-np.nanmedian(a[b]))
    return [i]+r+[s]
if __name__=='__main__':
    A=pd.read_pickle('hotpic.pkl')[['name','ra','dec','kind','T','g','plx','b']]; hot=(A['T']>45000)|A.kind.str.contains('sdO|O\\(|PG|DO|WD-|CSPN|\\[W',regex=True)|(A.kind=='random'); A=A[hot].reset_index(drop=True); t,_,_=h.sky2pix(3,A.ra.values,A.dec.values); o=np.argsort(t); print(len(A),flush=True)
    with ProcessPoolExecutor(2) as x: R=list(x.map(one,[(i,A.ra[i],A.dec[i]) for i in o],chunksize=250))
    B=pd.DataFrame(R,columns=['i']+[f'd{int(k)}' for k in np.arange(0,360,15)]+['s']).set_index('i').sort_index(); A.join(B).to_pickle('trailpic.pkl'); print('done')
