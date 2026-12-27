"""Does the light in the spectra follow the shape of the glow in the picture? Fits: line brightness = one constant for each survey + slope of the background + height x shape.
P is the list from spec.pts; t is a row of tables/shapes.csv: centre of the field (ra, dec), centre of the shape in arcmin from it (x east, y north), widths s1, s2 (sigma, arcmin), position angle pa of s1 from north through east.
Example: P=spec.pts(148.9,51.66,45.); match.run(P,dict(ra=148.9,dec=51.66,x=6.09,y=4.08,s1=12.29,s2=5.38,pa=50.),grad=True)"""
import numpy as np
LN=('O3','O3b','Ha','N2','Hb','S2a')
def shape(t,x,y):
    a=np.radians(t['pa']); u=(x-t['x'])*np.sin(a)+(y-t['y'])*np.cos(a); v=(x-t['x'])*np.cos(a)-(y-t['y'])*np.sin(a); return np.exp(-.5*((u/t['s1'])**2+(v/t['s2'])**2))
def trail(x,y,pa,L=20.,w=3.5):                                # a ridge from the star backwards, with a soft end after L arcmin
    a=np.radians(pa); u=x*np.sin(a)+y*np.cos(a); v=x*np.cos(a)-y*np.sin(a); return np.exp(-.5*(v/w)**2)*(u>-1)*np.where(u<L,1.,np.exp(-.5*((u-L)/4.)**2))
def arrays(P,ra,de,line):
    i=3+2*LN.index(line); Q=[(((p[0]-ra+180)%360-180)*np.cos(np.radians(de))*60,(p[1]-de)*60,p[i],p[i+1],p[2]) for p in P if p[i] is not None and p[i+1]]
    return [np.array(c) for c in zip(*Q)] if Q else [np.zeros(0)]*5
def reg(x,y,v,e,T,sv,grad=False):                             # weighted, wild values out, error from the scatter
    S=sorted(set(sv)); S=[s for s in S if (sv==s).sum()>=12]; ok=np.isin(sv,S); x,y,v,e,T,sv=(q[ok] for q in (x,y,v,e,T,sv))
    if len(v)<30: return None
    M=[T]+[(sv==s)*1. for s in S]+([x/60,y/60] if grad else []); M=np.array(M).T; k=np.ones(len(v),bool); e0=np.median(e)**2*.1; w=1/(e**2+e0)
    for _ in range(6):
        A=M[k]*np.sqrt(w[k])[:,None]; c,*_=np.linalg.lstsq(A,v[k]*np.sqrt(w[k]),rcond=None); r=v-M@c; z=r*np.sqrt(w); s=max(1.,1.4826*np.median(abs(z[k]-np.median(z[k])))); k=abs(z)<3.5*s
    A=M[k]*w[k][:,None]; I=np.linalg.pinv(M[k].T@A); B=(A*r[k][:,None]); C=I@(B.T@B)@I; return c[0],np.sqrt(C[0,0]),int(k.sum()),float(((T[k]>.5)).sum())
def run(P,t,lines=LN,grad=False):                             # for each line: height, error, height/error, spectra used, spectra inside half height
    R={}
    for l in lines:
        x,y,v,e,sv=arrays(P,t['ra'],t['dec'],l)
        if len(v)<30: continue
        q=reg(x,y,v,e,shape(t,x,y),sv,grad)
        if q: R[l]=(round(q[0],3),round(q[1],3),round(q[0]/q[1],1),q[2],int(q[3]))
    return R
