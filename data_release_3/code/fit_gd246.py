"""Fits the ionized zone of zone.py to the rings around GD 246 (tables/rings.csv): for each gas temperature and each boost of the photons above 35 eV, the density that fits best.
For each fit it also prints two things that the fit does not use: the Halpha light that the zone should add within 15 arcminutes (minus that at 42 to 60), and the ionized helium between the star and us."""
import csv,os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import zone
T,R,PC=56160.,.0142,1000/13.3025                                 # kelvin (Gianninas et al. 2011), Suns, parsecs (Gaia)
Q=[(float(r['ring_from_arcmin']),float(r['ring_to_arcmin']),float(r['OIII5007_R']),float(r['e_OIII5007_R'])) for r in csv.DictReader(open(H+'/../tables/rings.csv')) if r['number']=='Clofine-N20']
y=np.array([q[2] for q in Q]); e=np.array([q[3] for q in Q])
def light(n,Te,boost):
    Z=zone.zone(T,R,n,Te=Te,boost=boost); p,o=zone.sky(Z,n,Te=Te); return Z,np.degrees(p/PC)*60,o
def mean(am,s,a,b): x=np.linspace(a,b,40); return (np.interp(x,am,s,right=0.)*x).sum()/x.sum()
def rings(n,Te,boost):
    Z,am,o=light(n,Te,boost); far=mean(am,o[:,0],42,60)           # like the measurement: minus the ring from 42 to 60 arcminutes
    return np.array([mean(am,o[:,0],a,b)-far for a,b,_,_ in Q]),am,o[:,0]
if __name__=='__main__':
    print('gas temperature, boost, density per cm3, chi2 (errors of the fits, 5 degrees of freedom), Halpha within 15 arcmin (R), He II in front of the star (1e18 per cm2), rings')
    for Te in (7000.,9000.,11000.,13000.):
        for boost in (.5,1.,1.5,2.,2.5,3.,4.):
            G=[(float((((rings(n,Te,boost)[0]-y)/e)**2).sum()),n) for n in np.arange(.3,2.41,.05)]; c,n=min(G); Z,am,o=light(n,Te,boost); r,h,He1,He2,ne,O2=Z.T
            print(int(Te),boost,round(float(n),2),round(c,1),round(float(3.86*(mean(am,o[:,1],0,15)-mean(am,o[:,1],42,60))),2),round(float((n*.1*He1*np.gradient(r)*3.0857).sum()),2),np.round(rings(n,Te,boost)[0],2),flush=True)
