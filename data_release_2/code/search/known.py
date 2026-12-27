import re,csv,math,numpy as np
def tables(f):
    T=[];cur=None
    for l in open(f'cat/{f}.tsv',encoding='utf-8',errors='ignore'):
        l=l.rstrip('\n')
        if l.startswith('#Table'): cur=dict(head=None,rows=[]); T.append(cur); continue
        if l.startswith('#') or not l.strip() or cur is None: continue
        c=l.split('\t')
        if cur['head'] is None: cur['head']=c; cur['skip']=2; continue
        if cur['skip']>0: cur['skip']-=1; continue
        cur['rows'].append(dict(zip(cur['head'],[x.strip() for x in c])))
    return T
def fl(x,d=0.):
    m=re.search(r'\d+(?:[.,]\d+)?',str(x)); return float(m.group().replace(',','.')) if m else d
K=[]
def add(name,ra,de,r,kind):
    try: K.append((name,round(float(ra),5),round(float(de),5),round(float(r),3),kind))
    except ValueError: pass
seen=set()
for t in tables('gpn_pncat'):
    for r in t['rows']:
        k=r['PNG']+r['Name']
        if k in seen: continue
        seen.add(k); add(r['Name'] or r['PNG'],r['_RAJ2000'],r['_DEJ2000'],fl(r['MajDiam'])/120,'pn'+(r['PN?'] or ''))
def size(s):                                                # sizes as the lists write them, to a radius in arcmin
    v=fl(s); return v/2/(60 if ('sec' in s or '"' in s) else 1)
for f in ('pnnet_all','pnnet_unpublished'):
    for r in csv.DictReader(open(f'cat/{f}.csv')): add(r['name'],r['ra'],r['dec'],size(r['size']),'pn_amateur')
for t in tables('ledu'):
    for r in t['rows']: add(r['Name'],r['_RAJ2000'],r['_DEJ2000'],(fl(r['MajDiam'])/120 if 'MajDiam' in r else size(r.get('Size',''))),'pn_amateur')
for t in tables('mash')[:2]:
    for r in t['rows']: add('PHR'+r['Name'],r['_RAJ2000'],r['_DEJ2000'],fl(r['MajDiam'])/120,'pn')
for f,n,s,k in (('acker','Name',lambda r:.1,'pn'),('iphas','IPHASX',lambda r:fl(r['Dmaj'])/120,'pn'),('wisehii','WISE',lambda r:fl(r['Rad'])/60,'hii'),('mipsgal','MGE',lambda r:fl(r['Diam'])/120,'bubble'),('churchwell1','[CPA2006]',lambda r:fl(r['Rout']),'bubble'),('sh2','Sh2',lambda r:fl(r['Diam'])/2,'hii'),('lbn','Seq',lambda r:fl(r['Diam1'])/2,'neb'),('rcw','RCW',lambda r:fl(r['MajAxis'])/2,'hii'),('vdb','VdB',lambda r:max(fl(r['BRadMax']),1),'neb'),('ced','Ced',lambda r:max(fl(r['Dim1'])/2,1),'neb'),('refl','Seq',lambda r:1.,'neb'),('snr','SNR',lambda r:fl(r['MajDiam'])/2,'snr'),('glob','ID',lambda r:5.,'cl')):
    for r in tables(f)[0]['rows']: add(f+' '+r[n],r['_RAJ2000'],r['_DEJ2000'],s(r),k)
for r in tables('mwp')[0]['rows']+tables('mwp')[1]['rows']: add('MWP '+r['MWP'],r['_RAJ2000'],r['_DEJ2000'],fl(r.get('Reff')),'bubble')
for r in tables('ngc')[0]['rows']: add('NGC/IC '+r['Name'],r['_RAJ2000'],r['_DEJ2000'],max(fl(r['size'])/2,.2),{'Pl':'pn','Nb':'neb','Gb':'cl','OC':'cl','C+N':'neb','Gx':'gal'}.get(r['Type'],'ngc'))
for r in tables('pgc')[0]['rows']: add('PGC '+r['PGC'],r['_RAJ2000'],r['_DEJ2000'],10**fl(r['logD25'])*.1/2,'gal')
if __name__=="__main__": S=[(float(r['_RAJ2000']),float(r['_DEJ2000']),float(r['VTmag']) if r['VTmag'] else 9.,(float(r['BTmag'])-float(r['VTmag'])) if r['BTmag'] and r['VTmag'] else .5) for r in tables('tyc')[0]['rows']]
if __name__=="__main__": np.save('cat/stars.npy',np.array(S,'f8'))
if __name__=="__main__": w=csv.writer(open('cat/known.csv','w')); w.writerow(('name','ra','dec','r','kind')); w.writerows(K)
if __name__=="__main__": import collections; print(len(K),collections.Counter(k[4][:3] if not k[4].startswith('pn_') else k[4] for k in K)); print(len(S),'stars brighter than 8.5')
