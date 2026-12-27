"""Adds lists made from HASH (Chornay & Walton 2021, Gonzalez-Santamaria+ 2021, Frew+ 2013), central stars (Weidmann+ 2020), bow shocks (Kobulnicky+ 2016, Peri+ 2015), Herbig-Haro objects, and glows reported lately (others.csv)."""
import pandas as pd,numpy as np; from known import tables,fl
K=[]
def add(n,ra,de,r,k):
    try: K.append((n.strip(),float(ra),float(de),float(r),k))
    except ValueError: pass
for t in tables('cw21')[:1]:
    for r in t['rows']: add(r['Name'],r['pnRAdeg'] or r['_RAJ2000'],r['pnDEdeg'] or r['_DEJ2000'],fl(r['pnRad'])/60,'pn'+(r['pnStat'] or ''))
for t in tables('gs21')[:3]:
    for r in t['rows']:
        if 'OName' in r: add(r['OName'],r['_RAJ2000'],r['_DEJ2000'],.1,'pn')
for t in tables('frew13'):
    for r in t['rows']: add(r['Name'],r['_RAJ2000'],r['_DEJ2000'],fl(r.get('rap',''))*.6 if 'rap' in r else .1,'pn' if 'logFred' in r else 'pn_mimic')
for r in tables('weid20')[0]['rows']: add(r['Name'],r['_RAJ2000'],r['_DEJ2000'],.1,'pnstar')
for f in ('bow16','bow15'):
    for t in tables(f):
        for r in t['rows']:
            if '_RAJ2000' in r: add((r.get('Name') or f),r['_RAJ2000'],r['_DEJ2000'],.5,'bow')
for r in tables('hh')[0]['rows']: add('HH '+r['HH'],r['_RAJ2000'],r['_DEJ2000'],.5,'hh')
O=pd.read_csv('cat/others.csv')
for _,o in O.iterrows(): add(o['name'],o.ra,o.dec,o.r,'other')
D=pd.DataFrame(K,columns=['name','ra','dec','r','kind']); D.to_csv('cat/known2.csv',index=False)
if __name__=='__main__': print(len(D),D.kind.value_counts().to_dict()); print(D[D.name.str.contains('MWP|KPD 0005|PG 010')].to_string())
H=pd.read_csv('cat/hash.csv').fillna({'stat':'?'}); H=H.assign(kind='hash_'+H.stat,r=(H.diam/120).clip(lower=.1)); NEW=[('Pa J0637.4+3327',99.3675,33.4521,13.),('BD+28 4211 nebula (Ziegenbalg)',327.796,28.864,180.),('PG 1501+664 ring (Ziegenbalg)',225.6,66.21,81.)]
import healpy as hp; g=hp.Rotator(coord=['G','C'])
for n,l,b,r in (('G27.8-17.1',27.8,-17.1,120.),('G115.6+9.2',115.6,9.2,35.),('G190.5+25.3',190.5,25.3,120.),('G195.9+2.2',195.9,2.2,60.),('G239.9+7.0',239.9,7.,65.),('G191.4+11.1',191.4,11.1,95.),('G205.7-1.7',205.7,-1.7,60.),('G190.4+12.5',190.4,12.5,60.),('G206.6+6.1',206.6,6.1,120.),('G107.7-5.1',107.7,-5.1,95.),('G119.5+10.2 (CTA 1)',119.5,10.2,55.)): a,d=g(l,b,lonlat=True); NEW.append((n,float(a)%360,float(d),r))
D=pd.concat([D,H[['name','ra','dec','r','kind']],pd.DataFrame([(n,a,d,r,'other') for n,a,d,r in NEW],columns=D.columns)],ignore_index=True); D.to_csv('cat/known2.csv',index=False)
if __name__=='__main__': print(len(D)); print(pd.DataFrame(NEW).round(2).to_string())
Y=[]
for t in tables('yuan13'):
    if '_RAJ2000' in t['head']:
        for r in t['rows']:
            if r['Cat'] in 'BC': Y.append((('YL13 '+(r['Name'] or 'single '+r['recno'])),float(r['_RAJ2000']),float(r['_DEJ2000']),6.,'other'))
D=pd.concat([D,pd.DataFrame(Y,columns=D.columns)],ignore_index=True); D.to_csv('cat/known2.csv',index=False)
if __name__=='__main__': print(len(D),len(Y)); print([(y[0][5:],round(y[1],2),round(y[2],2)) for y in Y if 'single' in y[0]])
