"""Fits the ionized zone of zone.py to the rings around GD 246 (tables/rings.csv): for each gas temperature and each boost of the photons above 35 eV, the density that fits best."""
import csv,os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import zone
T,R,PC=56160.,.0142,1000/13.3025                                 # kelvin (Gianninas et al. 2011), Suns, parsecs (Gaia)
Q=[(float(r['ring_from_arcmin']),float(r['ring_to_arcmin']),float(r['OIII5007_R']),float(r['e_OIII5007_R'])) for r in csv.DictReader(open(H+'/../tables/rings.csv')) if r['number']=='Clofine-N20']
y=np.array([q[2] for q in Q]); e=np.array([q[3] for q in Q])
def rings(n,Te,boost):
    Z=zone.zone(T,R,n,Te=Te,boost=boost); p,o=zone.sky(Z,n,Te=Te); am=np.degrees(p/PC)*60; f=lambda a:np.interp(a,am,o[:,0],right=0.); far=np.mean([f(a) for a in np.linspace(42,60,40)]); out=[]   # like the measurement: minus the ring from 42 to 60 arcminutes
    for a,b,_,_ in Q: x=np.linspace(a,b,40); out.append((f(x)*x).sum()/x.sum()-far)
    return np.array(out),am,o[:,0]
if __name__=='__main__':
    print('temperature of the gas, boost, density per cm3, chi2 with the errors of the fits, rings')
    for Te in (7000.,9000.,11000.):
        for boost in (1.,1.5,2.,2.5,3.,4.):
            G=[(float((((rings(n,Te,boost)[0]-y)/e)**2).sum()),n) for n in np.arange(.4,2.41,.05)]; c,n=min(G); print(int(Te),boost,round(float(n),2),round(c,1),np.round(rings(n,Te,boost)[0],2))
