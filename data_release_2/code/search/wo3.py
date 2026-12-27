"""Large oxygen glows: every peak in the [O III] pictures of the wide pass, without stars, galaxies and known nebulas."""
from who import *; from scipy.spatial import cKDTree
D=pd.read_pickle('wide_ranked.pkl'); print(len(D),D.columns.tolist()[:80])
Q=D[(D.ch=='oiii')].copy(); print('oiii peaks',len(Q)); g=lambda k:Q[k] if k in Q else np.nan
Q['q']=np.arcsinh(Q.sn)-np.arcsinh(Q['p_oiii']); 
for lim in (4,5,6,8): print(lim,((Q.sn>lim)&(Q.ln>4)).sum(),((Q.sn>lim)&(Q.ln>4)&(Q.p_oiii<8)).sum())
V=vec(Q.ra.values,Q.dec.values); t=cKDTree(V); kn=np.zeros(len(Q),bool); nm=np.array(['']*len(Q),dtype=object)
for v,r,n,k in zip(KV,K.r.values,K.name.values,K.kind.values):
    if k in ('hii','bubble','cl','ngc','hh','bow','pn_mimic') : continue
    if k=='gal':
        if r<1.5: continue
        R=2.2*r
    elif k in ('neb',): R=min(r,60)
    else: R=max(5,1.3*min(r,200))
    j=t.query_ball_point(v,np.radians(R/60)); kn[j]=True; nm[j]=n
Q['kn'],Q['nm']=kn,nm; Q.to_pickle('wo3.pkl'); print('not known',(~kn).sum(), 'and strong',((~kn)&(Q.sn>5)&(Q.ln>4)&(Q.p_oiii<8)).sum())
