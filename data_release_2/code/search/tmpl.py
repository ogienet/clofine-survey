"""Shape of each glow in the NSNS oxygen picture: an elliptical Gaussian on a sloping background."""
import os; os.environ['OFF']='1'
from star import *; from scipy.optimize import least_squares; import json,sys
def field(k,ra,de,half,n):
    a=cut(k,ra,de,half,n); 
    if a is None: return None
    ok=np.isfinite(a); b=np.where(ok,a,np.nanmedian(a)); m=median_filter(b,9); d=b-m; s=1.4826*np.median(abs(d[ok]))+1e-6; bad=(d>3.5*s)|(d<-5*s); from scipy.ndimage import binary_dilation; bad=binary_dilation(bad,iterations=1); return np.where(ok&~bad,a,np.nan)
def fit(ra,de,half,s0=6.,x0=0.,y0=0.,mask=(),plane=True):
    n=int(round(2*half/.86)); a=field('oiii',ra,de,half,n); dd=np.linspace(-half,half,n); X,Y=np.meshgrid(-dd,dd[::-1]); ok=np.isfinite(a)
    for mx,my,mr in mask: ok&=np.hypot(X-mx,Y-my)>mr
    x,y,z=X[ok],Y[ok],a[ok]; sg=1.4826*np.median(abs(z-np.median(z)))
    def mod(p,x,y): A,cx,cy,s1,s2,t,c,gx,gy=p; u=(x-cx)*np.sin(t)+(y-cy)*np.cos(t); v=(x-cx)*np.cos(t)-(y-cy)*np.sin(t); return A*np.exp(-.5*((u/s1)**2+(v/s2)**2))+c+gx*x/half+gy*y/half
    best=None
    for t0 in (0.,.8,1.6,2.4):
        for f in (1.,1.6):
            p0=(np.percentile(z,99)-np.median(z),x0,y0,s0*f,s0/f,t0,np.median(z),0,0); lo=(0,x0-15,y0-15,1.5,1.5,-4,-99,-9 if plane else -1e-9,-9 if plane else -1e-9); hi=(99,x0+15,y0+15,half*.8,half*.8,8,999,9 if plane else 1e-9,9 if plane else 1e-9)
            try: r=least_squares(lambda p:(mod(p,x,y)-z)/sg,p0,bounds=(lo,hi),loss='soft_l1',f_scale=1.5)
            except Exception as e: continue
            if best is None or r.cost<best.cost: best=r
    p=best.x.copy()
    if p[4]>p[3]: p[3],p[4]=p[4],p[3]; p[5]+=np.pi/2
    p[5]%=np.pi; J=best.jac; 
    return p,sg,(X,Y,a,mod)
def pack(p,ra,de): return dict(ra=round(ra,4),dec=round(de,4),A=round(p[0],3),x=round(p[1],2),y=round(p[2],2),s1=round(p[3],2),s2=round(p[4],2),pa=round(np.degrees(p[5]),0))
F={ # name: ra dec half s0 x0 y0 mask
'GD300':(148.90,51.66,40,6,0,0,((-3.8,12.4,4),(7.5,11,4))),'o14':(183.05,62.04,30,4,0,0,()),'o63':(341.40,29.40,55,10,0,0,()),'o92':(323.534,6.849,40,6,0,0,()),'o100':(101.50,36.03,45,9,0,0,()),'o139':(276.288,77.927,45,6,0,0,()),'o119':(268.319,66.306,28,8,0,0,()),'o77':(57.131,.771,45,8,0,0,()),'o312':(184.43,62.522,40,6,0,0,()),
'WDJ0736':(114.05,14.747,75,14,0,0,()),'WDJ0513':(78.262,11.79,45,6,0,0,()),'WDJ1108':(167.19,-15.40,60,14,0,0,()),'GALEX1924':(291.30,53.05,60,12,0,0,()),'WDJ0710':(107.60,40.62,75,18,0,0,()),'o400':(337.49,10.31,40,6,0,0,()),'v94':(260.15,19.91,40,6,0,0,()),'PG0823':(126.707,54.467,45,9,0,0,()),
'PG0906':(137.65,59.53,45,8,0,0,()),'J0450':(72.687,-3.255,45,8,0,0,()),'WPS54':(147.858,53.159,75,15,0,0,()),'PG0046':(12.158,8.046,45,6,0,0,()),'WDJ0809':(122.341,19.40,45,6,0,0,()),'TON353':(132.27,24.75,45,6,0,0,()),'WDJ1705':(256.287,21.339,40,4,0,0,()),'WDJ1739':(264.928,37.134,40,6,0,0,()),'WDJ2251':(342.95,33.03,45,7,0,0,())}
if __name__=='__main__':
    out={}; ims=[]; px=200
    for k,(ra,de,h,s0,x0,y0,mk) in F.items():
        try: p,sg,(X,Y,a,mod)=fit(ra,de,h,s0,x0,y0,mk)
        except Exception as e: print(k,'failed',repr(e)[:80]); continue
        out[k]=pack(p,ra,de); D=np.radians(de); cx,cy=ra+p[1]/60/np.cos(D),de+p[2]/60; out[k].update(cra=round(cx,3),cdec=round(cy,3),rms=round(sg,2)); print(k,out[k],flush=True)
        b=np.where(np.isfinite(a),a,np.nanmedian(a)); bg=mod((0,)+tuple(p[1:]),X,Y); q=[G(b-bg,1.6),mod(p,X,Y)-bg,G(b-mod(p,X,Y),1.6)]; hi=max(p[0]*1.1,.3); I=Image.new('RGB',(3*(px+2),px+14),(12,12,16)); d=ImageDraw.Draw(I)
        for i,m in enumerate(q): I.paste(Image.fromarray((np.clip(m/hi*.8+.15,0,1)*255).astype('u1')).resize((px,px)),(i*(px+2),14))
        d.text((2,1),f"{k} A{p[0]:.2f} s {p[3]:.1f}x{p[4]:.1f}' at {p[1]:+.1f},{p[2]:+.1f}  {2*h:.0f}'",font=FT,fill=(255,230,120)); ims.append(I)
    json.dump(out,open('templates.json','w'),default=float); c=2; r=-(-len(ims)//c); W=Image.new('RGB',(c*(3*(px+2)+6),r*(px+16)))
    for i,I in enumerate(ims): W.paste(I,((i//r)*(3*(px+2)+6),(i%r)*(px+16)))
    W.save('look/tmpl.png')
