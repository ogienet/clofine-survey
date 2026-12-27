"""What is known at a place: nebulas (both lists), hot white dwarfs, hot subdwarfs."""
import numpy as np,pandas as pd; from known import tables; from group import vec
K=pd.concat([pd.read_csv('cat/known.csv'),pd.read_csv('cat/known2.csv')],ignore_index=True); KV=vec(K.ra.values,K.dec.values); K['r']=K.r.fillna(0)
H=[]
for r in tables('hotwd')[0]['rows']: H.append(r)
H=pd.DataFrame(H); S=pd.DataFrame(tables('hsd')[0]['rows'])
for d in (H,S): d['ra']=pd.to_numeric(d.RA_ICRS); d['dec']=pd.to_numeric(d.DE_ICRS); d['plx']=pd.to_numeric(d.Plx,errors='coerce')
HV,SV_=vec(H.ra.values,H.dec.values),vec(S.ra.values,S.dec.values)
def sep(V,ra,de): return np.degrees(np.arccos(np.clip(V@vec(np.array([ra]),np.array([de]))[0],-1,1)))*60
def who(ra,de,rad,gal=True):
    d=sep(KV,ra,de); q=K[d<rad+np.minimum(K.r.values*(K.kind!='gal').values,60)].copy(); q['d']=d[q.index]; q=q[(q.kind!='gal')|(q.r>.5)]; q=q[gal|(q.kind!='gal')]; q['k']=q.d/np.maximum(q.r,2); q=q.sort_values('k').drop_duplicates('name'); a=[f"{n} [{k}] {x:.1f}'/{r:.1f}'" for n,k,x,r in zip(q.name[:6],q.kind,q.d,q.r)]
    h=sep(HV,ra,de); i=np.nonzero(h<rad)[0]; i=i[np.argsort(h[i])][:4]; b=[f"{H.WDJname[j].strip()} {float(H.TeffH[j]):.0f}K G{float(H.Gmag[j]):.1f} {1000/H.plx[j]:.0f}pc {h[j]:.1f}'" for j in i]
    h=sep(SV_,ra,de); i=np.nonzero(h<rad)[0]; i=i[np.argsort(h[i])][:4]; c=[f"{S.Name[j].strip()} {S.SpClass[j].strip()} {1000/max(S.plx[j],.05):.0f}pc {h[j]:.1f}'" for j in i]
    return a,b,c
