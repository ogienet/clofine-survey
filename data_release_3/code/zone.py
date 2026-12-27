
"""The ionized zone of a hot white dwarf at rest in even gas: which light of doubly ionized oxygen should we see? A star that shines like a black body, hydrogen, helium and oxygen in balance between ionization and recapture, shell by shell from the star outward. Cross-sections: Verner et al. (1996). Capture rates near 10,000 K: hydrogen and helium from Osterbrock & Ferland (2006), oxygen from Nahar (1999); charge exchange O++ + H from Kingdon & Ferland (1996)."""
import numpy as np
PAR=dict(H1=(13.598,.4298,5.475e4,32.88,2.963,0,0,0),He1=(24.587,13.61,949.2,1.469,3.188,2.039,.4434,2.136),He2=(54.418,1.72,1.369e4,32.88,2.963,0,0,0),O2=(35.12,1.386,59.67,31.75,8.943,1.934e-2,21.31,1.503e-2),O3=(54.94,.1723,675.3,385.2,6.822,.1191,3.839e-3,.4569))
def sig(k,E):
    Et,E0,s0,ya,P,yw,y0,y1=PAR[k]; x=E/E0-y0; y=np.sqrt(x*x+y1*y1); return np.where(E>=Et,s0*1e-18*((x-1)**2+yw*yw)*y**(.5*P-5.5)*(1+np.sqrt(y/ya))**-P,0)
PC=3.0857e18; RS=6.957e10
def star(T,R,E): # photons per second and eV from a black body of temperature T and radius R (Suns)
    h,k,c=6.62607e-27,1.380649e-16,2.99792e10; ev=1.602177e-12; nu=E*ev/h; return 4*np.pi*(R*RS)**2*2*np.pi*nu**2/c**2/(np.expm1(np.minimum(E*ev/k/T,600)))*ev/h
def zone(T,R,n,Te=9000.,OH=3.2e-4,HeH=.1,rmax=4.,nr=700,boost=1.):
    E=np.concatenate([np.linspace(13.6,24.6,90),np.linspace(24.6,54.4,160)[1:],np.linspace(54.42,250,160)]); dE=np.gradient(E); L=star(T,R,E); L=np.where(E>35.12,L*boost,L); s={k:sig(k,E) for k in PAR}; t4=Te/1e4
    aH=2.59e-13*t4**-.73; aHe=2.73e-13*t4**-.7; aHe2=1.54e-12*t4**-.7; aO3=2.58e-12*t4**-.65; aO4=9e-12*t4**-.6; cx=1.04e-9*t4**.27; r=np.geomspace(.004,rmax,nr)*PC; tau=np.zeros_like(E); out=[]; rp=0.
    for x in r:
        F=L*np.exp(-tau)/(4*np.pi*x*x)*dE; G={k:(F*s[k]).sum() for k in s}; ne=n*1.1; h0=.01
        for _ in range(60):
            q=G['H1']/(ne*aH); h=1/(1+q); a=G['He1']/(ne*aHe); b=G['He2']/(ne*aHe2); He0=1/(1+a+a*b); He1=a*He0; He2=a*b*He0; ne1=n*(1-h+HeH*(He1+2*He2)); ne1=max(ne1,1e-4*n); 
            if abs(ne1-ne)<1e-5*n: break
            ne=.5*(ne+ne1)
        u=G['O2']/(ne*aO3+cx*n*h); w=G['O3']/(ne*aO4+7e-10*n*h); Op=(1-h)/(1+u+u*w); O2=u*Op; out.append((x/PC,h,He1,He2,ne,O2)); dx=x-rp; rp=x; tau=tau+dx*n*(h*s['H1']+HeH*(He0*s['He1']+He1*s['He2']))
        if h>.98: break
    return np.array(out)
def sky(Z,n,Te=9000.,OH=3.2e-4): # brightness in rayleighs at 5007 A and H-beta along the distance from the star on the sky
    r,h,_,_,ne,O2=Z.T; q=8.629e-6/np.sqrt(Te)*2.29*(Te/1e4)**.1/9*np.exp(-29169./Te)*.749; e5=ne*n*OH*O2*q; hb=ne*n*(1-h)*3.03e-14*(Te/1e4)**-.87; p=np.linspace(0,r.max()*.98,160); o=[]
    for b in p:
        l=np.linspace(0,np.sqrt(r.max()**2-b*b),900); x=np.hypot(l,b); o.append((2*np.trapezoid(np.interp(x,r,e5,left=e5[0]),l)*PC/1e6,2*np.trapezoid(np.interp(x,r,hb,left=hb[0]),l)*PC/1e6))
    return p,np.array(o)
