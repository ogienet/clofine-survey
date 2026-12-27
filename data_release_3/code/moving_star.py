"""What if the gas around GD 246 stands still while the star moves on? The star crosses even gas at a steady speed, seen from the side. Ahead of it the gas is ionized only up to a front at r0/cos(theta/2), where the photons just keep up with the gas that streams in (recapture of electrons left out there). Inside, hydrogen, helium and oxygen are followed in time along each streamline. Prints the 5007 A light in the same places as the measurement: rings, and the halves ahead of and behind the star. Two things that the fit does not use come with it: the Halpha light within 15 arcminutes (minus that at 42 to 60), and the ionized helium between the star and us. Compared with gas at rest in the local standard of rest, GD 246 moves at 33 km/s toward position angle 91 degrees."""
import os,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import zone
T,R,DPC,PC=56160.,.0142,75.17,3.0857e18
def flow(n,Te,v,boost=1.,OH=3.2e-4,nb=90,X=(1.6,-3.2),nx=4000,more=False):
    E=np.concatenate([np.linspace(13.6,24.6,90),np.linspace(24.6,54.4,160)[1:],np.linspace(54.42,250,160)]); dE=np.gradient(E); L=zone.star(T,R,E); L=np.where(E>35.12,L*boost,L); g=lambda k:(L*zone.sig(k,E)*dE).sum()/(4*np.pi*PC*PC)   # photoionizations per second at one parsec
    GH,G2,G3,Ga,Gb=g('H1'),g('O2'),g('O3'),g('He1'),g('He2'); Q=(L*dE).sum(); t4=Te/1e4; aH=2.59e-13*t4**-.73; aHe=2.73e-13*t4**-.7; aHe2=1.54e-12*t4**-.7; aO3=2.58e-12*t4**-.65; aO4=9e-12*t4**-.6; cx=1.04e-9*t4**.27; r0=np.sqrt(Q/(4*np.pi*n*v*1e5))/PC; ne=1.1*n
    b=np.linspace(.004,1.35,nb); x=np.linspace(X[0],X[1],nx); dt=abs(x[1]-x[0])*PC/(v*1e5); h=np.ones(nb); o2=np.zeros(nb); o3=np.zeros(nb); a1=np.zeros(nb); a2=np.zeros(nb); S=np.zeros((nx,nb)); SH=np.zeros((nx,nb)); He=np.zeros((nx,nb)); q=8.629e-6/np.sqrt(Te)*2.29*t4**.1/9*np.exp(-29169./Te)*.749
    for i,xx in enumerate(x):
        r=np.hypot(xx,b); th=np.arctan2(b,xx); inn=r<r0/np.maximum(np.cos(th/2),1e-3); w=np.where(inn,1/np.maximum(r,.01)**2,0.)
        A=GH*w; B=ne*(1-h)*aH; he=B/(A+B+1e-30); h=np.where(inn,he+(h-he)*np.exp(-(A+B)*dt),1.)           # neutral share of hydrogen
        up=G2*w; dn=ne*aO3+cx*n*h; u3=G3*w; d3=ne*aO4+7e-10*n*h; ion=np.where(inn,1-h,0.)
        eq=up*(ion-o3)/(up+dn+1e-30); o2=np.where(inn,eq+(o2-eq)*np.exp(-(up+dn)*dt),0.); e3=u3*(ion)/(u3+d3+1e-30)*o2/np.maximum(ion,1e-9); o3=np.where(inn,e3+(o3-e3)*np.exp(-(u3+d3)*dt),0.); S[i]=ne*n*OH*o2*q
        if more:                                                                                          # helium: a1 = share with one electron lost, a2 = with both lost
            c1,c2,d1,d2=Ga*w,Gb*w,ne*aHe,ne*aHe2; k=c1+d1; s=a1+a2; e1=c1/(k+1e-30); s=np.where(inn,e1+(s-e1)*np.exp(-k*dt),0.); f2=c2/(c2+d2+1e-30)*s; a2=np.where(inn,f2+(a2-f2)*np.exp(-(c2+d2)*dt),0.); a2=np.minimum(a2,s); a1=s-a2; He[i]=.1*n*a1; SH[i]=ne*n*(1-h)*3.03e-14*t4**-.87
    return (x,b,S,r0,SH,He) if more else (x,b,S,r0)
def sky(x,b,S,step=.02,half=1.4):
    Y=np.arange(-half,half+step/2,step); z=np.linspace(0,1.34,220); M=np.zeros((len(x[::20]),len(Y)))
    for j,y in enumerate(Y): c=np.hypot(y,z); k=np.clip((c-b[0])/(b[1]-b[0]),0,len(b)-1.001); i=k.astype(int); f=k-i; W=np.where(c<b[-1],1.,0.); s=S[::20]; M[:,j]=2*np.trapezoid((s[:,i]*(1-f)+s[:,i+1]*f)*W,z,axis=1)*PC/1e6
    return x[::20],Y,M
def places(n,Te,v,**k):
    x,b,S,r0=flow(n,Te,v,**k); X,Y,M=sky(x,b,S); am=np.degrees(1/DPC)*60; XX,YY=np.meshgrid(X*am,Y*am,indexing='ij'); r=np.hypot(XX,YY); pa=np.degrees(np.arctan2(YY,XX)); far=M[(r>42)&(r<60)].mean(); m=lambda s:float(M[s].mean()-far)
    ring=[m((r>=a)&(r<c)) for a,c in ((0,5),(5,10),(10,15),(15,20),(20,26),(26,33))]; q=lambda s,a,c:m(s&(r>a)&(r<c)); ah=abs(pa)<=90
    return r0*am,ring,[q(ah,1,15),q(~ah,1,15),q(ah,15,33),q(~ah,15,33)]
def unused(n,Te,v,**k):                                                                                   # Halpha within 15 arcminutes minus 42 to 60 (rayleighs); ionized helium from the star to us (per cm2)
    x,b,S,r0,SH,He=flow(n,Te,v,more=True,**k); X,Y,M=sky(x,b,SH); am=np.degrees(1/DPC)*60; XX,YY=np.meshgrid(X*am,Y*am,indexing='ij'); r=np.hypot(XX,YY); i=int(np.argmin(abs(x)))
    return 3.86*float(M[r<15].mean()-M[(r>42)&(r<60)].mean()),float(np.trapezoid(He[i],b)*PC)
if __name__=='__main__':
    y=np.array([.37,.33,.28,.12,.06,.04]); e=np.array([.07,.03,.03,.02,.02,.02]); yh=np.array([.268,.367,.041,.109]); eh=np.array([.037,.029,.021,.026])
    print('speed km/s, gas K, density, front ahead (arcmin), chi2 of the rings (5 degrees of freedom), chi2 of the halves (errors of the fits) | rings | ahead, behind at 1 to 15 arcmin, ahead, behind at 15 to 33 | Halpha (R), ionized helium (1e17 per cm2)')
    for v in (50.,33.,20.):
        for Te in (9000.,11000.,13000.,15000.,17000.):
            Z=[]
            for n in (.3,.4,.5,.6,.7,.8,.9,1.,1.2,1.4,1.7,2.,2.4): f,a,q=places(n,Te,v); Z.append((float((((np.array(a)-y)/e)**2).sum()),n,f,a,q))
            c,n,f,a,q=min(Z); ha,he=unused(n,Te,v); print(int(v),int(Te),n,round(f,1),round(c,1),round(float((((np.array(q)-yh)/eh)**2).sum()),1),'|',np.round(a,2),'|',np.round(q,2),'|',round(ha,2),round(he/1e17,1),flush=True)
