"""Puts peaks of different scales and picture sets that lie together into one glow, and looks up what is known there."""
import numpy as np,pandas as pd; from scipy.spatial import cKDTree
EYE=dict(fuv='UV',w4='IR',oiii='NB',ha='NB',lsb='LS',lsg='LS')
def vec(ra,de): a,d=np.radians(ra),np.radians(de); return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def group(D,link=1.5):
    D=D.sort_values('sn',ascending=False).reset_index(drop=True); V=vec(D.ra.values,D.dec.values); t=cKDTree(V); done=np.full(len(D),-1); G=[]
    for i in range(len(D)):
        if done[i]>=0: continue
        r=max(link,1.2*D.s[i]*12.88/60); j=[k for k in t.query_ball_point(V[i],np.radians(r/60)) if done[k]<0]; done[j]=len(G); q=D.loc[j]
        m=q.groupby('ch').sn.max(); G.append(dict(ra=D.ra[i],dec=D.dec[i],s=D.s[i],lead=D.ch[i],sn=D.sn[i],eyes=len({EYE[c] for c in m.index}),chans=' '.join(f'{c}{v:.0f}' for c,v in m.sort_values(ascending=False).items()),tot=float(np.sqrt((np.minimum(m.values,30)**2).sum())),**{c:m.get(c,0.) for c in EYE}))
    return pd.DataFrame(G)
def known(G,K):
    V=vec(G.ra.values,G.dec.values); t=cKDTree(V); A=vec(K.ra.values,K.dec.values); best=[('', '',9e9)]*len(G)
    rad=np.maximum(K.r.values*1.3,0)+1.2; rad=np.where(K.kind.str.startswith('pn'),np.maximum(rad,2.),rad)
    for a,r,n,k in zip(A,rad,K.name.values,K.kind.values):
        for i in t.query_ball_point(a,2*np.sin(np.radians(min(r,300)/60)/2)):
            d=np.degrees(2*np.arcsin(np.linalg.norm(V[i]-a)/2))*60/r; pr=(0 if k.startswith('pn') else 1 if k!='gal' else 2)
            if (pr,d)<(best[i][3] if len(best[i])>3 else 9,best[i][2]): best[i]=(n,k,d,pr)
    G['known']=[b[0] for b in best]; G['kind']=[b[1] for b in best]; return G
