"""Light of each glow in the NSNS pictures: rings around its centre in oxygen, hydrogen and sulfur (rayleighs, stars taken out)."""
import os; os.environ['OFF']='1'
from tmpl import *
T=json.load(open('templates.json')); T.update(json.load(open('templates2.json')))
L=['GD300','o63','o100','o92','o77','v396','o119','LB2','o400','v229','v141','v94b','o14','WDJ1108','o312','WDJ0710','WDJ0736','sB','WDJ0513','GALEX1924','PG0823']
def med(a,m): q=a[m&np.isfinite(a)]; return np.nanmean(q) if len(q) else np.nan
for n in L:
    t=T[n]; h=max(3.2*t['s1'],32); N_=int(round(2*h/.86)); dd=np.linspace(-h,h,N_); X,Y=np.meshgrid(-dd,dd[::-1]); a=np.radians(t['pa']); D=np.radians(t['dec']); cra,cde=t['ra']+t['x']/60/np.cos(D),t['dec']+t['y']/60
    u=X*np.sin(a)+Y*np.cos(a); v=X*np.cos(a)-Y*np.sin(a); r=np.sqrt((u/t['s1'])**2+(v/t['s2'])**2); o=[]
    for k in ('oiii','ha','sii'):
        kk='sha' if k=='ha' and t['dec']<-22 else k; f=field(kk,cra,cde,h,N_); bg=f[(r>2.4)&(r<3.4)&np.isfinite(f)]; b0=np.median(bg); 
        # error: scatter of same-size ellipses placed around
        rng=np.random.default_rng(3); z=[]
        for _ in range(60):
            th=rng.uniform(0,2*np.pi); d=rng.uniform(2.6,3.2)*t['s1']; F=field(kk,(cra+d*np.sin(th)/60/np.cos(D))%360,cde+d*np.cos(th)/60,h*.62,int(N_*.62)) if False else None
            break
        o.append(f"{k} {med(f,r<1)-b0:.2f} bg {b0:.2f}")
    # half-light size
    print(n,f"centre {cra:.3f} {cde:+.3f} FWHM {2.355*t['s1']:.0f}x{2.355*t['s2']:.0f}'",' | '.join(o),flush=True)
