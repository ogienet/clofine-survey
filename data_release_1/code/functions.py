"""The functions of the Clofine Survey's first round, as they stood on December 24, 2026. How the hitting orbits and the verdicts were made is in verdicts.py.
They were written for one running notebook: the names R, F2, MS, O, O2, codes, FB, VW, Z1 are tables that the notebook fills first."""

def fetch(u,f):
    if os.path.exists(f): return os.path.getsize(f)
    with ses.get(u,stream=True,timeout=120) as r:
        r.raise_for_status()
        with open(f+'.part','wb') as o:
            for c in r.iter_content(1<<20): o.write(c)
    os.rename(f+'.part',f); return os.path.getsize(f)


def cloud(r,n=NS,sig=1.0):
    """nominal orbit first, then n random orbits that fit the observations"""
    if r['cov'] is None: return orb.elem2state(r['el'],r['epoch'],O)
    w,V=np.linalg.eigh(r['cov']/np.sqrt(np.outer(np.diag(r['cov']),np.diag(r['cov'])))); s=np.sqrt(np.diag(r['cov'])); z=rng.standard_normal((n,6))
    X=r['el']+sig*(z*np.sqrt(np.clip(w,0,None)))@V.T*s; ok=(X[:,1]>0.01)&(X[:,0]>0)&(X[:,0]<3); X=X[ok]
    return orb.elem2state(np.vstack([r['el'],X]),r['epoch'],O)


padd=lambda m:np.convolve(m.astype(int),[1,1,1],'same')>0      # one day either side, for interpolation


def val(k,seg):
    m=re.search(k+r"\s*[:=]?\s*'?\s*([-+0-9.eENS]+)",seg); return m.group(1) if m else None


def gnom(ra,de,r0,d0):
    ra,de,r0,d0=[np.deg2rad(np.asarray(v,float)) for v in (ra,de,r0,d0)]; s=np.sin(de)*np.sin(d0)+np.cos(de)*np.cos(d0)*np.cos(ra-r0)
    return np.rad2deg(np.cos(de)*np.sin(ra-r0)/s),np.rad2deg((np.sin(de)*np.cos(d0)-np.cos(de)*np.sin(d0)*np.cos(ra-r0))/s),s>0


def hermite(t,tg,Y):
    """states between grid times; Y (...,ngrid,6)"""
    k=np.clip(np.searchsorted(tg,t)-1,0,len(tg)-2); h=tg[k+1]-tg[k]; s=(t-tg[k])/h; a=Y[...,k,:]; b=Y[...,k+1,:]; s_=s[:,None]; h_=h[:,None]
    p=(1+2*s_)*(1-s_)**2*a[...,:3]+s_*(1-s_)**2*h_*a[...,3:]+s_**2*(3-2*s_)*b[...,:3]+s_**2*(s_-1)*h_*b[...,3:]
    v=(6*s_**2-6*s_)*(a[...,:3]-b[...,:3])/h_+(1-4*s_+3*s_**2)*a[...,3:]+(3*s_**2-2*s_)*b[...,3:]
    return np.concatenate([p,v],-1), h<1.5


def prep(A):
    A=A.copy(); A['key']=A.archive_filename.str.extract(r'(c4d_\d{6}_\d{6})')[0]; A['ver']=A.archive_filename.str.extract(r'_ooi_[^_]+_(.+)\.fits')[0]; A=A[A.archive_filename.str.contains('_ooi_')&(A.release_date<='2026-12-24')]
    A=A.sort_values(['key','archive_filename']).drop_duplicates('key',keep='last').reset_index(drop=True); A['jd']=pd.to_datetime(A.dateobs_center,utc=True,format='ISO8601').dt.tz_localize(None).values.astype('datetime64[us]').astype('int64')/86400e6+2440587.5
    f=A.ifilter.str.split().str[0].fillna(''); A['f']=np.where(f.str.startswith('N'),f.str[:2],f); return A.sort_values('jd').reset_index(drop=True)


def observer(X):
    P,td=orb.site('W84',X.jd.values,codes,O); return P,td


def match(X,XO,Xt,dlist=None,vmax=24.8,rmax=1.5*3600):
    out=[]; ts=Xt; r0=X.ra_center.values.astype(float); d0=X.dec_center.values.astype(float)
    for d in (dlist or Cl):
        c=Cl[d]; g=c['tdb']; a=np.searchsorted(ts,g[0]); b=np.searchsorted(ts,g[-1])
        if b<=a: continue
        ix=np.arange(a,b); k=np.clip(np.searchsorted(g,ts[ix])-1,0,len(g)-2); ix=ix[(g[k+1]-g[k])<1.5]
        if len(ix)==0: continue
        Yn,ok=hermite(ts[ix],g,c['Y'][0]); q=Yn[:,:3]-XO[ix]; D=np.linalg.norm(q,axis=1); ra=np.rad2deg(np.arctan2(q[:,1],q[:,0])); de=np.rad2deg(np.arcsin(q[:,2]/D))
        xi,et,f=gnom(ra,de,r0[ix],d0[ix]); m=f&(np.hypot(xi,et)<1.2+rmax/3600); ix=ix[m]
        if len(ix)==0: continue
        Ya,_=hermite(ts[ix],g,c['Y']); RA,DE,DD=orb.place(Ya,None,XO[ix],O,ts[ix]); V,al,_,_=orb.vmag(R[d]['H'],Ya[0],XO[ix],O,ts[ix])
        xi,et,f=gnom(RA,DE,r0[ix][None],d0[ix][None]); inn=(xi[...,None]>Fx[:,0])&(xi[...,None]<Fx[:,1])&(et[...,None]>Fx[:,2])&(et[...,None]<Fx[:,3]); pin=inn[1:].any(-1).mean(0); nom=inn[0].any(-1)
        dx=(xi[1:]-xi[0])*3600; dy=(et[1:]-et[0])*3600; r90=np.percentile(np.hypot(dx,dy),90,axis=0)
        # motion from positions 0.01 day apart along the same path
        Y2=Ya[0].copy(); Y2[:,:3]=Y2[:,:3]+Y2[:,3:]*0.01; O2=XO[ix]+EV[ix]*0.01; q2=Y2[:,:3]-O2; D2=np.linalg.norm(q2,axis=1); ra2=np.rad2deg(np.arctan2(q2[:,1],q2[:,0])); de2=np.rad2deg(np.arcsin(q2[:,2]/D2)); q1=Ya[0][:,:3]-XO[ix]; D1=np.linalg.norm(q1,axis=1); ra1=np.rad2deg(np.arctan2(q1[:,1],q1[:,0])); de1=np.rad2deg(np.arcsin(q1[:,2]/D1))
        mx=((ra2-ra1+180)%360-180)*np.cos(np.deg2rad(de1))*3600/0.01/1440; my=(de2-de1)*3600/0.01/1440
        keep=(pin>0.02)&(V<vmax)&(r90<rmax)
        for j in np.where(keep)[0]:
            cc=inn[1:,j].mean(0); L=np.where(cc>0.02)[0]; e=X.iloc[ix[j]]
            out.append(dict(des=d,key=e.key,md5=e.md5sum,jd=e.jd,f=e.f,exp=float(e.exposure),V=float(V[j]),D=float(D1[j]),pin=float(pin[j]),nominal_on_chip=bool(nom[j]),r90=float(r90[j]),rx=float(mx[j]),ry=float(my[j]),ccds=','.join('%d:%.2f'%(F.hdu[l],cc[l]) for l in L),n_ccd=len(L),ra=float(RA[0,j]%360),dec=float(DE[0,j]),release=e.release_date,file=e.archive_filename))
    return pd.DataFrame(out)


def snr(Q):
    m5=Q.f.map(M5).fillna(23)+1.25*np.log10(Q.exp/90); mag=Q.V+Q.f.map(VB).fillna(0); L=np.hypot(Q.rx,Q.ry)*Q.exp/60; m5=m5-1.25*np.log10(1+0.67*L/1.1); return 5*10**(-0.4*(mag-m5)),L


def mpc(d):
    f=C+'mpc/'+d.replace(' ','_')+'.json'
    if not os.path.exists(f): return None
    j=json.load(open(f)); j=j[0] if isinstance(j,list) else j; a=pd.DataFrame(j.get('ADES_DF',[]))
    if len(a)==0: return a
    a['jd']=pd.to_datetime(a.obsTime if 'obsTime' in a else a.obstime,utc=True,format='ISO8601',errors='coerce').dt.tz_localize(None).values.astype('datetime64[us]').astype('int64')/86400e6+2440587.5
    return a


def reported(Q):
    o=np.full(len(Q),-1.0); w=np.zeros(len(Q),bool)
    for d,g in Q.groupby('des'):
        a=mpc(d)
        if a is None: continue
        s=a[a.stn.isin(['W84','807','I33'])]; o[g.index]=0
        for i,r in g.iterrows():
            if len(s) and (np.abs(s.jd-r.jd)*86400<r.exp/2+20).any(): o[i]=1
    return o


def getccd(md5,key,hdu,tries=3):
    """one detector of one picture; the place of a detector in the file can shift by one or two when others are missing"""
    want=FB[hdu]; f=C+'img/%s_%s.fits.fz'%(key,want)
    if os.path.exists(f): return f
    h=hdu; seen=set()
    for _ in range(5):
        for k in range(tries):
            try:
                r=requests.get('https://astroarchive.noirlab.edu/api/retrieve/%s/?hdus=0,%d'%(md5,h),headers=UA,timeout=240); r.raise_for_status(); break
            except Exception as e: err=str(e); time.sleep(4*(k+1))
        else: return 'ERR '+err[:120]
        open(f+'.part','wb').write(r.content)
        with fits.open(f+'.part') as hh: nm=hh[1].header.get('EXTNAME')
        if nm==want: os.rename(f+'.part',f); return f
        seen.add(h); s=(ORDER.index(want)-ORDER.index(nm)) if nm in ORDER else 1; h=h+s
        if h in seen or h<1: return 'ERR detector %s not in this picture (found %s)'%(want,nm)
    return 'ERR no match'


def exact(d,jd):
    """exact place, motion and spread for asteroid d at the picture time, by full integration"""
    r=R[d]; P,td=orb.site('W84',np.atleast_1d(jd),codes,O); dt=2/1440.
    if d not in CO: CO[d]=cloud(r)
    t3=np.concatenate([td-dt,td,td+dt]); Y=O.prop(CO[d],r['epoch'],t3); n=len(td); P0,_=orb.site('W84',np.atleast_1d(jd)-dt,codes,O); P2,_=orb.site('W84',np.atleast_1d(jd)+dt,codes,O)
    a,b,D=orb.place(Y[:,n:2*n],None,P,O,td); a0,b0,_=orb.place(Y[:1,:n],None,P0,O,td-dt); a2,b2,_=orb.place(Y[:1,2*n:],None,P2,O,td+dt); c=np.cos(np.deg2rad(b[0]))
    rx=((a2[0]-a0[0]+180)%360-180)*c*3600/4; ry=(b2[0]-b0[0])*3600/4; V,_,_,_=orb.vmag(r['H'],Y[0,n:2*n],P,O,td)
    return dict(ra=a[0]%360,dec=b[0],rx=rx,ry=ry,V=V,dx=((a[1:]-a[0]+180)%360-180)*c*3600,dy=(b[1:]-b[0])*3600,D=D[0])


def partials(d,jd,site='W84'):
    """change of place on the sky (arcsec) per 1-sigma change of each orbit element"""
    r=R[d]; s=np.sqrt(np.diag(r['cov'])); P,td=orb.site(site,np.atleast_1d(jd),codes,O); n=len(td); k=0.2
    X=[r['el']]+[r['el']+k*s*np.eye(6)[i]*sg for i in range(6) for sg in (1,-1)]; Y=O.prop(orb.elem2state(np.array(X),r['epoch'],O),r['epoch'],td); a,b,_=orb.place(Y,None,P,O,td); c=np.cos(np.deg2rad(b[0]))
    J=np.empty((2*n,6))
    for i in range(6): J[:n,i]=((a[1+2*i]-a[2+2*i]+180)%360-180)*c*3600/(2*k); J[n:,i]=(b[1+2*i]-b[2+2*i])*3600/(2*k)
    return J


def gain(d,jd,sig=0.2):
    r=R[d]; s=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(s,s); J=partials(d,jd)/sig
    # update in the space of the correlation matrix, by the Kalman form (stable when nearly singular)
    S=J@Cn@J.T+np.eye(len(J)); K=np.linalg.solve(S,J@Cn).T; Cp=Cn-K@(J@Cn); Cp=(Cp+Cp.T)/2
    e,q=r['el'][0],r['el'][1]; a=q/(1-e); ga=np.zeros(6); ga[0]=q/(1-e)**2; ga[1]=1/(1-e); g=ga*s
    v0=g@Cn@g; v1=max(g@Cp@g,1e-40); return np.sqrt(v0),np.sqrt(v1),a


def ccdimg(key,name):
    f=C+'img/%s_%s.fits.fz'%(key,name)
    if not os.path.exists(f): return None
    if f in IMC: return IMC[f]
    with fits.open(f) as hh: h0=hh[0].header.copy(); h=hh[1].header.copy(); im=hh[1].data.astype(np.float32)
    bad=~np.isfinite(im)|(im<=0); im[bad]=np.nanmedian(im[~bad]) if (~bad).any() else 0
    b=sep.Background(np.ascontiguousarray(im),mask=bad,bw=64,bh=64); s=im-b.back(); rms=b.rms()
    IMC[f]=dict(im=s,rms=rms,bad=bad,w=WCS(h),h=h,h0=h0,fwhm=float(h.get('FWHM') or h0.get('FWHM') or 4.3),zp=h0.get('MAGZERO'),depth=h0.get('PHOTDPTH'),sky=float(np.median(b.back())))
    if len(IMC)>60: IMC.pop(next(iter(IMC)))
    return IMC[f]


def pixmotion(w,ra,de,rx,ry,dt):
    """pixel displacement for a motion rx, ry (arcsec/min, east and north) over dt minutes"""
    c=np.cos(np.deg2rad(de)); p=w.all_world2pix([[ra,de],[ra+rx*dt/3600/c,de+ry*dt/3600]],0); return p[1]-p[0],p[0]


def trail(dx,dy,L,th,s):
    """unit-flux Gaussian spot of width s smeared over length L at angle th"""
    u=dx*np.cos(th)+dy*np.sin(th); v=-dx*np.sin(th)+dy*np.cos(th)
    if L<0.3: return np.exp(-(u*u+v*v)/2/s/s)/(2*np.pi*s*s)
    return np.exp(-v*v/2/s/s)/np.sqrt(2*np.pi)/s*(erf((u+L/2)/np.sqrt(2)/s)-erf((u-L/2)/np.sqrt(2)/s))/2/L


def look(d,e,hdu=None,extra=0.0):
    x0=exact(d,e.jd); h=hdu or int(max(e.ccds.split(','),key=lambda c:float(c.split(':')[1])).split(':')[0]); I=ccdimg(e.key,FB[h])
    if I is None: return None
    (mx,my),(px,py)=pixmotion(I['w'],x0['ra'][0],x0['dec'][0],x0['rx'][0],x0['ry'][0],e.exp/60); L=np.hypot(mx,my); th=np.arctan2(my,mx); s=I['fwhm']/2.355; ny,nx=I['im'].shape
    dx=x0['dx'][:,0]; dy=x0['dy'][:,0]; cov=np.cov(dx,dy)+np.eye(2)*0.15**2; R3=3.5*np.sqrt(np.linalg.eigvalsh(cov)[1])+extra
    hs=int(np.ceil(R3/0.2626+L/2+25)); X0,Y0=int(round(px)),int(round(py)); x1,x2,y1,y2=max(0,X0-hs),min(nx,X0+hs+1),max(0,Y0-hs),min(ny,Y0+hs+1)
    if x2-x1<20 or y2-y1<20: return dict(state='off',px=px,py=py,I=I,x0=x0,L=L,th=th)
    c=I['im'][y1:y2,x1:x2]; iv=1/I['rms'][y1:y2,x1:x2]**2; iv=np.where(I['bad'][y1:y2,x1:x2],0,iv).astype(float); k=int(np.ceil(L/2+4*s)); g=np.arange(-k,k+1); GX,GY=np.meshgrid(g,g); K=trail(GX,GY,L,th,s)
    num=fftconvolve(c*iv,K[::-1,::-1],'same'); den=fftconvolve(iv,K[::-1,::-1]**2,'same'); full=(K**2).sum()*np.median(iv[iv>0]) if (iv>0).any() else 1; sn=np.where(den>0.4*full,num/np.sqrt(np.maximum(den,1e-30)),0)
    yy,xx=np.mgrid[y1:y2,x1:x2]; ra,de=I['w'].all_pix2world(np.c_[xx.ravel(),yy.ravel()],0).T; ox=(((ra-x0['ra'][0]+180)%360-180)*np.cos(np.deg2rad(x0['dec'][0]))*3600).reshape(xx.shape); oy=((de-x0['dec'][0])*3600).reshape(xx.shape)
    ic=np.linalg.inv(cov); m2=ic[0,0]*ox**2+2*ic[0,1]*ox*oy+ic[1,1]*oy**2; ins=(m2<3.7**2)&(den>0.4*full)
    r=dict(state='ok',px=px,py=py,I=I,x0=x0,L=L,th=th,s=s,box=(x1,x2,y1,y2),cov=cov,seen=float((den>0.4*full)[(m2<3.7**2)].mean()) if (m2<3.7**2).any() else 0.0,sn=sn)
    if not ins.any(): r['state']='masked'; return r
    j=np.argmax(np.where(ins,sn,-9)); jy,jx=np.unravel_index(j,sn.shape); r.update(peak=float(sn[jy,jx]),pkx=x1+jx,pky=y1+jy)
    # fit position, flux and local sky at the peak
    q=int(np.ceil(L/2+4*s+6)); a1,a2,b1,b2=max(0,x1+jx-q),min(nx,x1+jx+q+1),max(0,y1+jy-q),min(ny,y1+jy+q+1); cc=I['im'][b1:b2,a1:a2]; sg=I['rms'][b1:b2,a1:a2]; YY,XX=np.mgrid[b1:b2,a1:a2]; al=np.cos(th); be=np.sin(th)
    near=(np.abs(-(XX-x1-jx)*be+(YY-y1-jy)*al)<4*s+3)&(np.abs((XX-x1-jx)*al+(YY-y1-jy)*be)<L/2+4*s+4)&~I['bad'][b1:b2,a1:a2]
    f0=max(num[jy,jx]/max(den[jy,jx],1e-30),1.0); gn=4.3; 
    def res(p): 
        m=p[2]*f0*trail(XX-p[0],YY-p[1],L,th,s*p[4]); return ((cc-m-p[3]*sg.mean())/np.sqrt(sg**2+np.maximum(m,0)/gn))[near]
    try:
        S0=least_squares(res,[x1+jx,y1+jy,1,0,1],bounds=([x1+jx-8,y1+jy-8,0.05,-3,0.6],[x1+jx+8,y1+jy+8,20,3,2.2]),loss='soft_l1',f_scale=3); JT=S0.jac.T@S0.jac; ce=np.sqrt(np.diag(np.linalg.pinv(JT)))
        ra,de=I['w'].all_pix2world([[S0.x[0],S0.x[1]]],0)[0]; r.update(fx=S0.x[0],fy=S0.x[1],ra=ra,dec=de,ox=((ra-x0['ra'][0]+180)%360-180)*np.cos(np.deg2rad(x0['dec'][0]))*3600,oy=(de-x0['dec'][0])*3600,flux=S0.x[2]*f0,ex=ce[0]*0.2626,ey=ce[1]*0.2626,chi=float(np.median(np.abs(res(S0.x)))/0.6745),wid=S0.x[4])
        if I['zp']: r['mag']=I['zp']-2.5*np.log10(max(r['flux'],1e-3))
    except Exception as ex: r['fiterr']=str(ex)[:80]
    return r


def depth(n):
    b={"outfields":["md5sum","depth","seeing","MAGZERO","MAGZPT","PHOTDPTH","FWHM"],"search":[["instrument","decam"],["proc_type","instcal"],["prod_type","image"],["caldat",n,n]]}
    for k in range(4):
        try:
            r=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000',json=b,headers=UA,timeout=120); r.raise_for_status(); return [(x['md5sum'],x.get('depth'),x.get('seeing'),x.get('MAGZERO'),x.get('MAGZPT'),x.get('PHOTDPTH')) for x in r.json()[1:]]
        except Exception as e: err=str(e)[:200]; time.sleep(3*(k+1))
    return err


def lookx(d,key,x0,hdu,extra=0.0,hmin=260,hmax=900,nsig=3.7):
    e=QN.loc[(d,key)]; name=FB[int(hdu)]; I=ccdimg(key,name)
    if I is None: return dict(des=d,key=key,state='missing')
    (mx,my),(px,py)=pixmotion(I['w'],x0['ra'][0],x0['dec'][0],x0['rx'][0],x0['ry'][0],e.exp/60); L=np.hypot(mx,my); th=np.arctan2(my,mx); s=I['fwhm']/2.355; ny,nx=I['im'].shape
    dx=x0['dx'][:,0]; dy=x0['dy'][:,0]; cov=np.cov(dx,dy)+np.eye(2)*0.15**2; R3=3.5*np.sqrt(np.linalg.eigvalsh(cov)[1])+extra
    base=dict(des=d,key=key,hdu=int(hdu),name=name,px=px,py=py,L=L*0.2626,th=th,fwhm=s*2.355*0.2626,zp=I['zp'],depth=I['depth'],R3=R3,V=float(x0['V'][0]),exp=float(e.exp),f=e.f,jd=float(e.jd))
    hs=int(np.ceil(R3/0.2626+L/2+25)); hs=min(max(hs,hmin),hmax); X0,Y0=int(round(px)),int(round(py)); x1,x2,y1,y2=max(0,X0-hs),min(nx,X0+hs+1),max(0,Y0-hs),min(ny,Y0+hs+1)
    if x2-x1<20 or y2-y1<20: return dict(base,state='off')
    c=I['im'][y1:y2,x1:x2]; bad=I['bad'][y1:y2,x1:x2]; iv=np.where(bad,0,1/I['rms'][y1:y2,x1:x2]**2).astype(float); k=int(np.ceil(L/2+4*s)); g=np.arange(-k,k+1); GX,GY=np.meshgrid(g,g); K=trail(GX,GY,L,th,s)
    num=fftconvolve(c*iv,K[::-1,::-1],'same'); den=fftconvolve(iv,K[::-1,::-1]**2,'same'); full=(K**2).sum()*np.median(iv[iv>0]) if (iv>0).any() else 1; good=den>0.4*full; sn=np.where(good,num/np.sqrt(np.maximum(den,1e-30)),0)
    yy,xx=np.mgrid[y1:y2,x1:x2]; ra,de=I['w'].all_pix2world(np.c_[xx.ravel(),yy.ravel()],0).T; ox=(((ra-x0['ra'][0]+180)%360-180)*np.cos(np.deg2rad(x0['dec'][0]))*3600).reshape(xx.shape); oy=((de-x0['dec'][0])*3600).reshape(xx.shape)
    ic=np.linalg.inv(cov); m2=ic[0,0]*ox**2+2*ic[0,1]*ox*oy+ic[1,1]*oy**2; el=m2<nsig**2
    if not el.any(): el=np.hypot(ox,oy)<0.6
    ins=el&good; r=dict(base,state='ok',seen=float(good[el].mean()),box=(x1,x2,y1,y2),area=float(ins.sum()*0.2626**2))
    # what the filter would give for the predicted brightness
    if I['zp']: r['snp']=float(10**(-0.4*(x0['V'][0]-VB.get(e.f[0] if e.f[:2]!='VR' else 'VR',0.3)-I['zp']))*np.sqrt(full))
    if not ins.any(): r['state']='masked'; return r
    j=np.argmax(np.where(ins,sn,-9)); jy,jx=np.unravel_index(j,sn.shape); pk=float(sn[jy,jx]); r.update(peak=pk)
    mx5=(sn==maximum_filter(sn,size=int(2*np.ceil(s)+3)))&(sn>=max(pk,3))&good; out=~el&good; r['pfa']=float(mx5[out].sum()/max(out.sum(),1)*ins.sum())
    q=int(np.ceil(L/2+4*s+6)); a1,a2,b1,b2=max(0,x1+jx-q),min(nx,x1+jx+q+1),max(0,y1+jy-q),min(ny,y1+jy+q+1); cc=I['im'][b1:b2,a1:a2]; sg=I['rms'][b1:b2,a1:a2]; YY,XX=np.mgrid[b1:b2,a1:a2]; al=np.cos(th); be=np.sin(th)
    nr=(np.abs(-(XX-x1-jx)*be+(YY-y1-jy)*al)<4*s+3)&(np.abs((XX-x1-jx)*al+(YY-y1-jy)*be)<L/2+4*s+4)&~I['bad'][b1:b2,a1:a2]; f0=max(num[jy,jx]/max(den[jy,jx],1e-30),1.0)
    def fit(LL):
        def res(p):
            m=p[2]*f0*trail(XX-p[0],YY-p[1],LL,th,s*p[4]); return ((cc-m-p[3]*sg.mean())/np.sqrt(sg**2+np.maximum(m,0)/4.3))[nr]
        S0=least_squares(res,[x1+jx,y1+jy,1,0,1],bounds=([x1+jx-8,y1+jy-8,0.02,-3,0.6],[x1+jx+8,y1+jy+8,20,3,2.2]),loss='soft_l1',f_scale=3); return S0,res
    try:
        S0,res=fit(L); ce=np.sqrt(np.diag(np.linalg.pinv(S0.jac.T@S0.jac))); ra,de=I['w'].all_pix2world([[S0.x[0],S0.x[1]]],0)[0]
        r.update(fx=S0.x[0],fy=S0.x[1],ra=ra,dec=de,ox=((ra-x0['ra'][0]+180)%360-180)*np.cos(np.deg2rad(x0['dec'][0]))*3600,oy=(de-x0['dec'][0])*3600,flux=S0.x[2]*f0,ex=ce[0]*0.2626,ey=ce[1]*0.2626,chi=float(np.median(np.abs(res(S0.x)))/0.6745),wid=S0.x[4],cost=float(2*S0.cost),nfit=int(nr.sum()))
        if I['zp']: r['mag']=I['zp']-2.5*np.log10(max(r['flux'],1e-3))
        if L>2*s: S1,_=fit(0.0); r['cost0']=float(2*S1.cost)
        r['nsig']=float(np.sqrt(ic[0,0]*r['ox']**2+2*ic[0,1]*r['ox']*r['oy']+ic[1,1]*r['oy']**2))
    except Exception as ex: r['fiterr']=str(ex)[:80]
    # a small picture for the eye: centred on the prediction
    h2=int(min(max(R3/0.2626+L/2+20,45),260)); u1,u2,v1,v2=max(0,X0-h2),min(nx,X0+h2+1),max(0,Y0-h2),min(ny,Y0+h2+1); z=np.full((2*h2+1,2*h2+1),np.nan,np.float32); z[v1-(Y0-h2):v2-(Y0-h2),u1-(X0-h2):u2-(X0-h2)]=(I['im']/I['rms'])[v1:v2,u1:u2]; r['cut']=z; r['c0']=(X0-h2,Y0-h2); return r


def ready(): 
    z=[]
    for t in near.itertuples():
        h=int(max(t.ccds.split(','),key=lambda c:float(c.split(':')[1])).split(':')[0]) if (t.des,t.key) not in JH else JH[(t.des,t.key)]
        f=C+'img/%s_%s.fits.fz'%(t.key,FB[h])
        if os.path.exists(f) and time.time()-os.path.getmtime(f)>5 and (t.des,t.key) not in LK: z.append((t.des,t.key,h))
    return z


def runlook(limit=None,nproc=8,keys=None):
    z=ready()[:limit] if keys is None else keys; t0=time.time()
    for d,k,h in z:
        if (d,k) not in XE: XE[(d,k)]=exact(d,QN.loc[(d,k)].jd)
    t1=time.time()
    with mp.get_context('fork').Pool(nproc,maxtasksperchild=6) as P:
        rs=[P.apply_async(wl,(d,k,XE[(d,k)],h)) for d,k,h in z]
        for (d,k,h),a in zip(z,rs):
            try: LK[(d,k)]=a.get(timeout=90)
            except Exception as ex: LK[(d,k)]=dict(des=d,key=k,state='error',err=str(ex)[:200])
    print(len(z),'looked at; places %.0fs, pictures %.0fs'%(t1-t0,time.time()-t1))


def share(f): f.__module__='ck'; f.__qualname__=f.__name__; setattr(ck,f.__name__,f); return f


def table():
    T=pd.DataFrame([{a:b for a,b in r.items() if a not in('cut',)} for r in LK.values()]); return T


def wl(*a):
    IMC.clear(); r=lookx(*a); IMC.clear(); return r


def wctl(d,k,x0,h,sh):
    IMC.clear(); o=[]
    for a,b in sh:
        x=dict(x0); x['ra']=x0['ra']+a/3600/np.cos(np.deg2rad(x0['dec'])); x['dec']=x0['dec']+b/3600
        r=lookx(d,k,x,h); r.pop('cut',None); r['sx']=a; r['sy']=b; o.append(r)
    IMC.clear(); return o


def rss(): return int(open('/proc/self/statm').read().split()[1])*4096/1e9


def size(v):
    try:
        if isinstance(v,pd.DataFrame): return v.memory_usage(deep=True).sum()
        if isinstance(v,np.ndarray): return v.nbytes
        if isinstance(v,dict): return sum(size(x) for x in list(v.values())[:3000])
        if isinstance(v,(list,tuple)): return sum(size(x) for x in v[:3000])
    except Exception: pass
    return 0


def predict(d,els,jd):
    """places (deg) of many element sets at picture times"""
    r=R[d]; P,td=orb.site('W84',np.atleast_1d(jd),codes,O); Y=O.prop(orb.elem2state(np.atleast_2d(els),r['epoch'],O),r['epoch'],td); a,b,D=orb.place(Y,None,P,O,td); return a,b,D


def fitorb(d,jd,ra,de,sx,rate=None,pa=None,st=0.3,nit=8,prior=True):
    """best orbit for JPL's solution (as prior) plus these places; sx = error per place in arcsec, st = clock error in s along the motion"""
    r=R[d]; s=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(s,s); jd=np.atleast_1d(jd); n=len(jd); z=np.zeros(6); Cz=Cn.copy(); hist=[]
    W=np.zeros((2*n,2*n)); 
    for i in range(n):
        S=np.eye(2)*sx[i]**2
        if rate is not None: u=np.array([np.sin(pa[i]),np.cos(pa[i])]); S=S+np.outer(u,u)*(rate[i]/60*st)**2
        W[np.ix_([i,n+i],[i,n+i])]=S
    c=np.cos(np.deg2rad(de)); 
    for it in range(nit):
        k=np.maximum(0.3*np.sqrt(np.clip(np.diag(Cz),1e-30,None)),1e-6); X=[r['el']+z*s]+[r['el']+(z+sg*k*np.eye(6)[i])*s for i in range(6) for sg in (1,-1)]
        a,b,_=predict(d,np.array(X),jd); J=np.empty((2*n,6))
        for i in range(6): J[:n,i]=((a[1+2*i]-a[2+2*i]+180)%360-180)*c*3600/(2*k[i]); J[n:,i]=(b[1+2*i]-b[2+2*i])*3600/(2*k[i])
        y=np.r_[((ra-a[0]+180)%360-180)*c*3600,(de-b[0])*3600]
        # posterior about the prior mean: minimise (y-J dz)'W^-1(..)+(z+dz)'Cn^-1(z+dz); Kalman form about z=0
        yy=y+J@z; Sg=J@Cn@J.T+W; K=np.linalg.solve(Sg,J@Cn).T; zn=K@yy; Cz=Cn-K@(J@Cn); Cz=(Cz+Cz.T)/2; dz=zn-z; z=zn; hist.append(np.abs(dz/np.sqrt(np.clip(np.diag(Cz),1e-30,None))).max())
        if hist[-1]<0.01: break
    a,b,_=predict(d,(r['el']+z*s)[None],jd); rr=np.r_[((ra-a[0]+180)%360-180)*c*3600,(de-b[0])*3600]; chi_o=float(rr@np.linalg.solve(W,rr)); w,V=np.linalg.eigh(Cn); g=w>1e-14*w.max(); q=V.T@z; chi_p=float((q[g]**2/w[g]).sum())
    e,q0=r['el'][0],r['el'][1]; gv=np.zeros(6); gv[0]=q0/(1-e)**2; gv[1]=1/(1-e); gs=gv*s
    return dict(z=z,Cz=Cz,rx=rr[:n],ry=rr[n:],chi=chi_o+chi_p,chi_obs=chi_o,chi_prior=chi_p,dof=2*n,sa0=float(np.sqrt(gs@Cn@gs)),sa1=float(np.sqrt(max(gs@Cz@gs,1e-40))),it=len(hist),last=hist[-1],W=W,pull=np.array([np.sqrt(rr[[i,n+i]]@np.linalg.solve(W[np.ix_([i,n+i],[i,n+i])],rr[[i,n+i]])) for i in range(n)]))


def err(h): return np.sqrt(np.clip(h.ex,0.01,2)**2+np.clip(h.ey,0.01,2)**2+0.1**2)


def evid(d):
    h=HT[(HT.des==d)&HT.keep]; f=FT[d]; n=len(h); mv=False
    if n>=2:
        x=(h.ra-h.ra.iloc[0])*np.cos(np.deg2rad(h.dec.iloc[0]))*3600; y=(h.dec-h.dec.iloc[0])*3600; mv=bool(np.hypot(x,y).max()>2.0)
    st=bool(((h.L>2.0)&(h.dstar>25)&(h.wid<2)).any()); return dict(des=d,n=n,moving=mv,streak=st,snr=float(np.sqrt((h.peak**2).sum())),best=float(h.peak.max()),R3=float(h.R3.max()),chi=f['chi'],dof=f['dof'],gain=f['sa0']/f['sa1'])


def tile(d,k,px=132,half=None):
    r=LK[(d,k)]; z=r['cut']; h2=(z.shape[0]-1)//2; w=int(min(max(r['L']/0.2626/2+22,30),h2)) if half is None else half
    # centre on the find, not on the prediction
    cx,cy=r['fx']-r['c0'][0],r['fy']-r['c0'][1]; x0,y0=int(round(cx)),int(round(cy)); c=np.full((2*w+1,2*w+1),np.nan,np.float32)
    ya,yb,xa,xb=max(0,y0-w),min(z.shape[0],y0+w+1),max(0,x0-w),min(z.shape[1],x0+w+1)
    if yb>ya and xb>xa: c[ya-(y0-w):yb-(y0-w),xa-(x0-w):xb-(x0-w)]=z[ya:yb,xa:xb]
    s=max(1.0,(2*w+1)/px*1.0); g=gaussian_filter(np.nan_to_num(c),0.7+0.3*(s-1)); lo,hi=-1.2,max(4.0,min(0.6*np.nanmax(g[w-4:w+5,w-4:w+5]),60)); v=np.clip((g-lo)/(hi-lo),0,1)**0.7
    im=Image.fromarray((v*255).astype(np.uint8)).transpose(Image.FLIP_TOP_BOTTOM).resize((px,px),Image.BILINEAR).convert('RGB'); dr=ImageDraw.Draw(im); f=px/(2*w+1); qx=(r['px']-r['c0'][0]-x0+w)*f; qy=px-(r['py']-r['c0'][1]-y0+w)*f
    dr.line([(qx-7,qy),(qx-3,qy)],fill=(255,120,60)); dr.line([(qx+3,qy),(qx+7,qy)],fill=(255,120,60)); return im


def sheetof(rows,out,cols=12,px=132):
    n=len(rows); R0=(n+cols-1)//cols; S=Image.new('RGB',(cols*(px+4),R0*(px+26)),(28,28,34)); dr=ImageDraw.Draw(S)
    for i,(d,k,t) in enumerate(rows):
        x,y=(i%cols)*(px+4),(i//cols)*(px+26)
        try: S.paste(tile(d,k,px),(x,y))
        except Exception as e: dr.text((x+4,y+40),str(e)[:20],fill=(255,80,80))
        dr.text((x+2,y+px+1),d,fill=(255,255,255)); dr.text((x+2,y+px+12),t,fill=(170,200,255))
    os.makedirs('look',exist_ok=True); S.save(out)


def dl(sql,fmt='csv',to=60):
    r=requests.get('https://datalab.noirlab.edu/query/query',params=dict(sql=sql,ofmt=fmt,async_='false'),headers={**UA,'X-DL-AuthToken':'anonymous.0.0.anon_access'},timeout=to); return r.status_code,r.text


def m5(f,exp): 
    b='VR' if f[:2]=='VR' else f[:1]; return M5.get(b,22.5)+1.25*np.log10(np.maximum(exp,1)/90.)


def compare_for(ra,de,jd,mag,f,rate,n=2):
    s=np.abs(Xd-de)<1.2; ix=np.where(s)[0]; xi,et,g=gnom(ra,de,Xr[ix],Xd[ix]); ix=ix[g&(np.hypot(xi,et)<1.15)]; xi,et,g=gnom(ra,de,Xr[ix],Xd[ix]); mm=12/3600; inn=(xi[:,None]>Fx[:,0]+mm)&(xi[:,None]<Fx[:,1]-mm)&(et[:,None]>Fx[:,2]+mm)&(et[:,None]<Fx[:,3]-mm); on=inn.any(1); ix=ix[on]; ch=inn[on].argmax(1)
    if len(ix)==0: return []
    dt=np.abs(X.jd.values[ix]-jd); ok=(dt*1440*rate>5)&(dt>0.01)&(Xm[ix]>mag+0.4)
    if ok.sum()==0: ok=(dt*1440*rate>5)&(dt>0.01)&(Xm[ix]>mag-0.1)
    ix=ix[ok]; ch=ch[ok]; dt=dt[ok]
    if len(ix)==0: return []
    ff=X.f.values[ix].astype(str); same=np.array([a[:1]==f[:1] for a in ff]); sc=np.log10(dt+0.02)-0.8*same-0.5*np.clip(Xm[ix]-mag-0.4,0,1.5); o=np.argsort(sc)[:n]
    return [(X.key.values[ix[i]],X.md5sum.values[ix[i]],int(F.hdu.values[ch[i]]),float(X.jd.values[ix[i]]),ff[i],float(X.exposure.values[ix[i]])) for i in o]


def wpk(d,key,x0,hdu,smin=4.0,nsig=4.0,hmax=1500):
    """all peaks of the matched filter inside the ellipse where the asteroid can be"""
    IMC.clear(); e=QN.loc[(d,key)]; name=FB[int(hdu)]; I=ccdimg(key,name)
    if I is None: return []
    (mx,my),(px,py)=pixmotion(I['w'],x0['ra'][0],x0['dec'][0],x0['rx'][0],x0['ry'][0],e.exp/60); L=np.hypot(mx,my); th=np.arctan2(my,mx); s=I['fwhm']/2.355; ny,nx=I['im'].shape
    dx=x0['dx'][:,0]; dy=x0['dy'][:,0]; cov=np.cov(dx,dy)+np.eye(2)*0.2**2; R3=4*np.sqrt(np.linalg.eigvalsh(cov)[1])
    hs=int(min(np.ceil(R3/0.2626+L/2+30),hmax)); X0,Y0=int(round(px)),int(round(py)); x1,x2,y1,y2=max(0,X0-hs),min(nx,X0+hs+1),max(0,Y0-hs),min(ny,Y0+hs+1)
    if x2-x1<20 or y2-y1<20: return []
    c=I['im'][y1:y2,x1:x2]; bad=I['bad'][y1:y2,x1:x2]; rm=I['rms'][y1:y2,x1:x2]; iv=np.where(bad,0,1/rm**2).astype(float); k=int(np.ceil(L/2+4*s)); g=np.arange(-k,k+1); GX,GY=np.meshgrid(g,g); K=trail(GX,GY,L,th,s)
    # clip bright stars, so that a star on the streak does not swamp it
    cc=np.minimum(c,12*rm)
    out=[]
    for tag,im in (('full',c),('clip',cc)):
        num=fftconvolve(im*iv,K[::-1,::-1],'same'); den=fftconvolve(iv,K[::-1,::-1]**2,'same'); full=(K**2).sum()*np.median(iv[iv>0]) if (iv>0).any() else 1; good=den>0.35*full; sn=np.where(good,num/np.sqrt(np.maximum(den,1e-30)),0)
        yy,xx=np.mgrid[y1:y2,x1:x2]; mxf=(sn==maximum_filter(sn,size=int(2*np.ceil(1.2*s)+3)))&(sn>smin); jy,jx=np.where(mxf)
        if len(jy)==0: continue
        ra,de=I['w'].all_pix2world(np.c_[jx+x1,jy+y1],0).T; ox=((ra-x0['ra'][0]+180)%360-180)*np.cos(np.deg2rad(x0['dec'][0]))*3600; oy=(de-x0['dec'][0])*3600; ic=np.linalg.inv(cov); m2=ic[0,0]*ox**2+2*ic[0,1]*ox*oy+ic[1,1]*oy**2
        for i in np.where(m2<nsig**2)[0]:
            y,x=jy[i],jx[i]; w=int(np.ceil(1.5*s)); core=c[max(0,y-w):y+w+1,max(0,x-w):x+w+1]/rm[max(0,y-w):y+w+1,max(0,x-w):x+w+1]
            out.append(dict(des=d,key=key,tag=tag,x=int(x+x1),y=int(y+y1),sn=float(sn[y,x]),amp=float(num[y,x]/den[y,x]),ra=float(ra[i]),dec=float(de[i]),ox=float(ox[i]),oy=float(oy[i]),ns=float(np.sqrt(m2[i])),top=float(core.max()),L=float(L*0.2626),jd=float(e.jd),zp=I['zp'],exp=float(e.exp)))
    IMC.clear(); return out


def allpeaks(ds,nproc=6,**kw):
    z=[(d,k,JH[(d,k)]) for (d,k) in LK if d in ds]; o=[]
    with mp.get_context('fork').Pool(nproc,maxtasksperchild=6) as P:
        for a in [P.apply_async(wpk,(d,k,XE[(d,k)],h),kw) for d,k,h in z]:
            try: o+=a.get(timeout=150)
            except Exception as ex: print('x',str(ex)[:80])
    return pd.DataFrame(o)


def magof(flux,zp,f,exp): z=zp if zp else Z1.get('VR' if f[:2]=='VR' else f[:1],25.0)+2.5*np.log10(exp); return z-2.5*np.log10(np.maximum(flux,1e-3))


def wall(nproc=6):
    z=[(d,k,JH[(d,k)]) for (d,k),r in LK.items() if r['state'] in('ok','masked')]; o=[]; bad=[]
    with mp.get_context('fork').Pool(nproc,maxtasksperchild=6) as P:
        for (d,k,h),a in zip(z,[P.apply_async(wpk,(d,k,XE[(d,k)],h)) for d,k,h in z]):
            try: o+=a.get(timeout=150)
            except Exception as ex: bad.append((d,k,str(ex)[:60]))
    return pd.DataFrame(o),bad


def linkfit(d,P,lo=-2.0,hi=1.8,seedmax=40,verbose=False):
    p=P[(P.des==d)&(P.dm>lo)&(P.dm<hi)&(P.sn>4)].sort_values('sn',ascending=False); 
    if len(p)==0: return None
    # one entry per spot
    keep=[]; 
    for r in p.itertuples():
        if not any(q.key==r.key and np.hypot((q.ra-r.ra)*np.cos(np.deg2rad(r.dec))*3600,(q.dec-r.dec)*3600)<max(1.0,0.35*r.L) for q in keep): keep.append(r)
    keys=[k for (dd,k) in LK if dd==d]; best=None
    S={k:[q for q in keep if q.key==k] for k in keys}
    def fit(sel):
        jd=np.array([q.jd for q in sel]); o=np.argsort(jd); sel=[sel[i] for i in o]; jd=jd[o]
        x=[XE[(d,q.key)] for q in sel]; rt=np.array([np.hypot(a['rx'][0],a['ry'][0]) for a in x]); pa=np.array([np.arctan2(a['rx'][0],a['ry'][0]) for a in x])
        sx=np.array([0.15+0.9/max(q.sn,4)+0.03*min(q.L,30) for q in sel]); return sel,fitorb(d,jd,np.array([q.ra for q in sel]),np.array([q.dec for q in sel]),sx,rt,pa)
    def pred(f,k):
        r=R[d]; s=np.sqrt(np.diag(r['cov'])); jd=QN.loc[(d,k)].jd; w,V=np.linalg.eigh(f['Cz']); w=np.clip(w,0,None); Z=[f['z']]+[f['z']+sg*np.sqrt(w[i])*V[:,i] for i in range(6) for sg in (1,-1)]
        a,b,_=predict(d,r['el']+np.array(Z)*s,jd); c=np.cos(np.deg2rad(b[0,0])); dx=((a[1:,0]-a[0,0]+180)%360-180)*c*3600; dy=(b[1:,0]-b[0,0])*3600; J=np.c_[(dx[0::2]-dx[1::2])/2,(dy[0::2]-dy[1::2])/2]; return a[0,0],b[0,0],J.T@J
    for q0 in keep[:seedmax]:
        try: sel,f=fit([q0])
        except Exception as e: continue
        for it in range(3):
            new=[]
            for k in keys:
                a,b,Cv=pred(f,k); xx=XE[(d,k)]; u=np.array([xx['rx'][0],xx['ry'][0]]); rt=np.hypot(*u); u=u/max(rt,1e-9); c=None
                for q in S[k]:
                    se=0.15+0.9/max(q.sn,4)+0.03*min(q.L,30); W=Cv+np.eye(2)*se**2+np.outer(u,u)*(rt/60*0.3)**2; v=np.array([((q.ra-a+180)%360-180)*np.cos(np.deg2rad(b))*3600,(q.dec-b)*3600]); m=v@np.linalg.solve(W,v)
                    if m<14:
                        sc=min(q.sn,15)**2-m*2-2*q.dm**2
                        if c is None or sc>c[0]: c=(sc,q)
                if c: new.append(c[1])
            if not any(q.key==q0.key for q in new): new.append(q0)
            if set((q.key,q.x,q.y) for q in new)==set((q.key,q.x,q.y) for q in sel): break
            try: sel,f=fit(new)
            except Exception as e: break
        sc=sum(min(q.sn,15)**2 for q in sel)-2*f['chi']-2*sum(q.dm**2 for q in sel)
        if best is None or sc>best[0]: best=(sc,sel,f)
    return best


def wms(d,key,x0,hdu,xg,yg):
    """careful place, brightness and streak shape at a chosen spot; length and direction are then left free"""
    IMC.clear(); e=QN.loc[(d,key)]; name=FB[int(hdu)]; I=ccdimg(key,name); (mx,my),_=pixmotion(I['w'],x0['ra'][0],x0['dec'][0],x0['rx'][0],x0['ry'][0],e.exp/60); L=np.hypot(mx,my); th=np.arctan2(my,mx); s=I['fwhm']/2.355; ny,nx=I['im'].shape
    q=int(np.ceil(L/2+4*s+8)); a1,a2,b1,b2=max(0,xg-q),min(nx,xg+q+1),max(0,yg-q),min(ny,yg+q+1); cc=I['im'][b1:b2,a1:a2]; sg=I['rms'][b1:b2,a1:a2]; YY,XX=np.mgrid[b1:b2,a1:a2]; al,be=np.cos(th),np.sin(th); bd=I['bad'][b1:b2,a1:a2]
    U=(XX-xg)*al+(YY-yg)*be; Vv=-(XX-xg)*be+(YY-yg)*al
    # leave out stars: anything much brighter than the streak beside or on it
    sm=gaussian_filter(np.where(bd,0,cc),0.8); core=(np.abs(Vv)<1.2*s)&(np.abs(U)<L/2); lev=np.median(sm[core]) if core.sum()>5 else sm.max(); lim=max(3.0*lev,5*sg.mean()*0.35) if L>4*s else np.inf; star=(sm>lim+4*sg*0.4)&~((np.abs(Vv)<1.5*s)&(sm<2.2*lev+3*sg*0.4)) if L>4*s else np.zeros_like(bd)
    if L>4*s and star.any(): star=maximum_filter(star,size=int(2*np.ceil(1.5*s)+1))
    nr=(np.abs(Vv)<4*s+4)&(np.abs(U)<L/2+4*s+5)&~bd&~star
    r=dict(des=d,key=key,hdu=int(hdu),x=xg,y=yg,L=L*0.2626,th=th,fw=s*2.355*0.2626,used=float(nr.sum()/max(((np.abs(Vv)<4*s+4)&(np.abs(U)<L/2+4*s+5)).sum(),1)),jd=float(e.jd),exp=float(e.exp),f=e.f,V=float(x0['V'][0]),zp=I['zp'],depth=I['depth'],rate=float(np.hypot(x0['rx'][0],x0['ry'][0])),pa=float(np.arctan2(x0['rx'][0],x0['ry'][0])))
    K0=trail(XX-xg,YY-yg,L,th,s); w0=np.where(nr,1/sg**2,0); f0=max((cc*K0*w0).sum()/max((K0**2*w0).sum(),1e-30),5.0)
    def res(p,LL,tt):
        m=p[2]*f0*trail(XX-p[0],YY-p[1],LL,tt,s*p[4]); return ((cc-m-p[3]*sg.mean())/np.sqrt(sg**2+np.maximum(m,0)/4.3))[nr]
    lo=[xg-8,yg-8,0.02,-3,0.6]; hi=[xg+8,yg+8,30,3,2.2]; S0=least_squares(lambda p:res(p,L,th),[xg,yg,1,0,1],bounds=(lo,hi),loss='soft_l1',f_scale=2.5); ce=np.sqrt(np.diag(np.linalg.pinv(S0.jac.T@S0.jac)))
    ra,de=I['w'].all_pix2world([[S0.x[0],S0.x[1]]],0)[0]; r.update(fx=S0.x[0],fy=S0.x[1],ra=float(ra),dec=float(de),flux=S0.x[2]*f0,sn=float(S0.x[2]/ce[2]),ex=ce[0]*0.2626,ey=ce[1]*0.2626,wid=S0.x[4],cost=2*S0.cost,npx=int(nr.sum()))
    N=least_squares(lambda p:((cc-p[0]*sg.mean())/sg)[nr],[0.0],loss='soft_l1',f_scale=2.5); r['dnull']=2*N.cost-2*S0.cost
    P=least_squares(lambda p:res(p,0.0,th),[xg,yg,1,0,1],bounds=(lo,hi),loss='soft_l1',f_scale=2.5); r['dstar']=2*P.cost-2*S0.cost
    if L>2*s:
        try:
            G=least_squares(lambda p:res(p[:5],np.abs(p[5]),p[6]),list(S0.x)+[L,th],bounds=(lo+[0,th-0.8],hi+[2.2*L+10,th+0.8]),loss='soft_l1',f_scale=2.5,x_scale=[1,1,1,1,1,max(L/10,1),0.1]); cg=np.sqrt(np.diag(np.linalg.pinv(G.jac.T@G.jac))); r.update(Lf=abs(G.x[5])*0.2626,eL=cg[5]*0.2626,dth=np.rad2deg(G.x[6]-th),eth=np.rad2deg(cg[6]))
        except Exception as ex: pass
    # a clean cut-out for pictures
    h2=int(min(max(L/2+28,40),420)); X0,Y0=int(round(S0.x[0])),int(round(S0.x[1])); z=np.full((2*h2+1,2*h2+1),np.nan,np.float32); u1,u2,v1,v2=max(0,X0-h2),min(nx,X0+h2+1),max(0,Y0-h2),min(ny,Y0+h2+1); z[v1-(Y0-h2):v2-(Y0-h2),u1-(X0-h2):u2-(X0-h2)]=(I['im']/I['rms'])[v1:v2,u1:u2]; r['cut']=z; r['c0']=(X0-h2,Y0-h2); IMC.clear(); return r


def wbl(j,sn_mag):
    IMC.clear(); I=ccdimg(j['ckey'],FB[int(j['hdu'])])
    if I is None: return dict(des=j['des'],key=j['key'],ckey=j['ckey'],state='missing')
    s=I['fwhm']/2.355; px,py=I['w'].all_world2pix([[j['ra'],j['dec']]],0)[0]; ny,nx=I['im'].shape; X0,Y0=int(round(px)),int(round(py)); h=45
    if not(5<px<nx-5 and 5<py<ny-5): return dict(des=j['des'],key=j['key'],ckey=j['ckey'],state='off')
    x1,x2,y1,y2=max(0,X0-h),min(nx,X0+h+1),max(0,Y0-h),min(ny,Y0+h+1); c=I['im'][y1:y2,x1:x2]; rm=I['rms'][y1:y2,x1:x2]; bd=I['bad'][y1:y2,x1:x2]; iv=np.where(bd,0,1/rm**2).astype(float); k=int(np.ceil(4*s)); g=np.arange(-k,k+1); GX,GY=np.meshgrid(g,g); K=trail(GX,GY,0,0,s)
    num=fftconvolve(c*iv,K[::-1,::-1],'same'); den=fftconvolve(iv,K[::-1,::-1]**2,'same'); sn=num/np.sqrt(np.maximum(den,1e-30)); yy,xx=np.mgrid[y1:y2,x1:x2]; d=np.hypot(xx-px,yy-py)*0.2626; m=d<1.2; full=(K**2).sum()*np.median(iv[iv>0]) if (iv>0).any() else 1
    zp=I['zp'] if I['zp'] else Z1.get('VR' if str(j['cf'])[:2]=='VR' else str(j['cf'])[:1],25.0)+2.5*np.log10(j['cexp']); jj=np.argmax(np.where(m,sn,-9)); amp=(num/np.maximum(den,1e-30)).ravel()[jj]; lim=zp-2.5*np.log10(5/np.sqrt(full)); z=np.full((2*h+1,2*h+1),np.nan,np.float32); z[y1-(Y0-h):y2-(Y0-h),x1-(X0-h):x2-(X0-h)]=(c/rm); IMC.clear()
    return dict(des=j['des'],key=j['key'],ckey=j['ckey'],state='ok',cf=j['cf'],peak=float(np.where(m,sn,-9).max()),mag_there=float(zp-2.5*np.log10(max(amp,1e-3))),lim5=float(lim),bad=float(bd[m].mean()),mag=j['mag'],cut=z)


def shifted(x0,a,b): 
    x=dict(x0); x['ra']=x0['ra']+a/3600/np.cos(np.deg2rad(x0['dec'])); x['dec']=x0['dec']+b/3600; return x


def wallctl(seed,nproc=4,R3max=40):
    rg=np.random.default_rng(seed); sh={d:(lambda r,t:(r*np.cos(t),r*np.sin(t)))(rg.uniform(35,70),rg.uniform(0,2*np.pi)) for d in LT.des.unique()}
    z=[(d,k,JH[(d,k)]) for (d,k),r in LK.items() if r['state'] in('ok','masked') and r.get('R3',99)<R3max]; o=[]; bad=0
    sh={d:((s[0]*(1+LK[(d,k)]['R3']/60)),(s[1]*(1+LK[(d,k)]['R3']/60))) for d,s in sh.items() for k in [next(k for (dd,k) in LK if dd==d)]  if 'R3' in LK[(d,k)]}
    with mp.get_context('fork').Pool(nproc,maxtasksperchild=6) as P:
        for (d,k,h),a in zip(z,[P.apply_async(wpk,(d,k,shifted(XE[(d,k)],*sh[d]),h)) for d,k,h in z if d in sh]):
            try: o+=a.get(timeout=120)
            except Exception as ex: bad+=1
    Pc=pd.DataFrame(o); Pc['f']=[info.loc[(d,k)].f for d,k in zip(Pc.des,Pc.key)]; Pc['f1']=[('VR' if f[:2]=='VR' else f[:1]) for f in Pc.f]; Pc['V']=[float(XE[(d,k)]['V'][0]) for d,k in zip(Pc.des,Pc.key)]; Pc['mag']=[magof(a,z if z==z else None,f,e) for a,z,f,e in zip(Pc.amp,Pc.zp,Pc.f,Pc.exp)]; Pc['dm']=Pc.mag-(Pc.V-[VB.get(f,0.3) for f in Pc.f1])
    a=np.array([sh[d][0] for d in Pc.des]); b=np.array([sh[d][1] for d in Pc.des]); Pc['dec']=Pc.dec-b/3600; Pc['ra']=Pc.ra-a/3600/np.cos(np.deg2rad(Pc.dec)); return Pc,len({d for d,_,_ in z}),bad


def summ(LF): 
    rows=[]
    for d,(sc,sel,f) in LF.items(): rows.append(dict(des=d,n=len(sel),sn=float(np.sqrt(sum(q.sn**2 for q in sel))),best=max(q.sn for q in sel),pp=f['chi']/f['dof'],L=max(q.L for q in sel),nk=len({q.key for q in sel}),mv=(lambda r,e:float(np.hypot((r-r[0])*np.cos(np.deg2rad(e[0]))*3600,(e-e[0])*3600).max()))(np.array([q.ra for q in sel]),np.array([q.dec for q in sel])),R3=max(LK[(d,q.key)].get('R3',99) for q in sel)))
    return pd.DataFrame(rows)


def getvi(d):
    f=C+'vi/'+d.replace(' ','_')+'.json'
    if not os.path.exists(f): return None,None
    j=json.load(open(f)); return j.get('summary'),pd.DataFrame(j.get('data',[]))


def earth(t): return O2.body(100,np.atleast_1d(t))


def vjd(s): 
    y,m,dd=s.split('-'); return pd.Timestamp('%s-%s-01'%(y,m)).to_julian_date()+float(dd)-1.0   # already begins at noon-based JD: Timestamp midnight -> x.5


def bplane(Y,t):
    """miss vector (AU) and speed of states Y (n,6) relative to the Earth near time t, straight-line"""
    P,V=earth(t); q=Y[:,:3]-P[0]; w=Y[:,3:]-V[0]; tt=-(q*w).sum(1)/(w*w).sum(1); return q+w*tt[:,None],w,tt


def solvevi(d,N=1501,smax=5.0,ipfrac=0.999,maxvi=80,verbose=False):
    s,v=getvi(d); r=R[d]; v=v.copy(); v['ipf']=v.ip.astype(float); v['jd']=[vjd(x) for x in v.date]; v['sv']=pd.to_numeric(v.sigma_vi,errors='coerce'); v=v.sort_values('ipf',ascending=False); v=v[:maxvi]; tv=v.jd.values
    sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); w=np.clip(w,1e-30,None); L1=V[:,-1]*np.sqrt(w[-1]); Li=V/np.sqrt(w)   # chi = |Li' z|
    g=np.linspace(-smax,smax,N); X=r['el']+np.outer(g,L1)*sd; ok_=(X[:,1]>0)&(X[:,0]>0)&(X[:,0]<1); g=g[ok_]; X=X[ok_]; o=np.argsort(tv); ts=tv[o]
    Y=O2.prop(orb.elem2state(X,r['epoch'],O2),r['epoch'],ts,rtol=1e-11,atol=1e-13); out=[None]*len(tv)
    for a,ti in enumerate(ts):
        b,wv,tt=bplane(Y[:,a],ti); D=np.linalg.norm(b,axis=1); D=np.where(np.abs(tt)<30,D,9); best=None
        for j in np.argsort(D)[:3]:
            z=g[j]*L1.copy(); t=ti; good=False; lam=1.0
            for it in range(25):
                k=1e-7*np.maximum(1,0)*np.ones(6); 
                # steps: small in units of each element's error, shrunk until the map is locally straight
                h=min(1e-3,0.2*max(D[j] if it==0 else dn,1e-6)/0.01*1e-3)
                Z=[z]+[z+sg*h*np.eye(6)[i] for i in range(6) for sg in (1,-1)]; Yy=O2.prop(orb.elem2state(r['el']+np.array(Z)*sd,r['epoch'],O2),r['epoch'],[t],rtol=1e-12,atol=1e-14)[:,0]; bb,ww,tt=bplane(Yy,t)
                e3=ww[0]/np.linalg.norm(ww[0]); e1=np.cross(e3,[0,0,1.0]); e1/=np.linalg.norm(e1); e2=np.cross(e3,e1); E=np.stack([e1,e2]); b0=E@bb[0]; dn=np.linalg.norm(b0)
                if dn<1.0*RE_: good=True; break
                J=np.stack([(E@(bb[1+2*i]-bb[2+2*i]))/(2*h) for i in range(6)],1); S=J@Cn@J.T; 
                try: zn=Cn@J.T@np.linalg.solve(S,-b0+J@z)
                except Exception: break
                st=zn-z; m=np.abs(Li.T@st).max(); f=min(1.0,0.5/max(m,1e-12)) if it<6 else min(1.0,0.15/max(m,1e-12)); z=z+f*st; t=t+np.clip(tt[0],-0.5,0.5)
                if np.linalg.norm(Li.T@z)>9: break
            if good:
                sg=float(np.linalg.norm(Li.T@z)); 
                if abs(t-ti)<0.6 and (best is None or sg<best['sig']): best=dict(z=z.copy(),sig=sg,miss=dn/RE_,t=t,it=it)
        out[o[a]]=best
    v['sol']=out; return s,v


def wrap(a): return (a+np.pi)%(2*np.pi)-np.pi


def lam_diff(Y,t):
    """angle along the sky track between asteroid and Earth, seen from the Sun, in the asteroid's own orbit plane"""
    S,_=O2.body(0,[t]); E,_=earth(t); p=Y[:,:3]-S[0]; v=Y[:,3:]; h=np.cross(p,v); h/=np.linalg.norm(h,axis=1)[:,None]; e=(E[0]-S[0])[None]; e=e-(e*h).sum(1)[:,None]*h; e/=np.linalg.norm(e,axis=1)[:,None]; q=p/np.linalg.norm(p,axis=1)[:,None]
    return np.arctan2((np.cross(e,q)*h).sum(1),(e*q).sum(1))


def solvevi2(d,N=1200,maxvi=25,smax=None,rt=1e-11):
    s,v=getvi(d); r=R[d]; v=v.copy(); v['ipf']=v.ip.astype(float); v['jd']=[vjd(x) for x in v.date]; v['sv']=pd.to_numeric(v.sigma_vi,errors='coerce').fillna(2.0); v=v.sort_values('ipf',ascending=False).reset_index(drop=True); tot=v.ipf.sum(); v=v[:maxvi]; tv=v.jd.values
    sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); w=np.clip(w,1e-30,None); L1=V[:,-1]*np.sqrt(w[-1]); Li=V/np.sqrt(w); chi=lambda z: float(np.linalg.norm(Li.T@z))
    def run(Z,ts): return O2.prop(orb.elem2state(r['el']+np.atleast_2d(Z)*sd,r['epoch'],O2),r['epoch'],ts,rtol=rt,atol=1e-13)
    sm=smax or min(max(v.sv.max()+0.8,2.0),6.0); g=np.linspace(-sm,sm,N); ts=np.unique(tv); Y=run(np.outer(g,L1),ts); cand=[]
    for i,t in enumerate(tv):
        a=np.searchsorted(ts,t); u=lam_diff(Y[:,a],t); du=wrap(np.diff(u)); j=np.where((np.sign(u[:-1])!=np.sign(u[1:]))&(np.abs(u[:-1])+np.abs(u[1:])<np.pi)&(np.abs(du)<2.5))[0]
        for q in j: s0=g[q]-u[q]*(g[q+1]-g[q])/(u[q+1]-u[q]); cand.append([i,a,g[q],g[q+1],u[q],u[q+1],s0])
    if not cand: v['sol']=[None]*len(v); return s,v,tot
    K=pd.DataFrame(cand,columns=['i','a','s0','s1','u0','u1','s']); K['pref']=np.abs(np.abs(K.s)-v.sv.values[K.i]); K=K.sort_values(['i','pref']).groupby('i').head(8).reset_index(drop=True)
    for it in range(4):   # regula falsi along the line of variations
        Yk=run(np.outer(K.s.values,L1),ts); u=np.array([lam_diff(Yk[k:k+1,K.a[k]],ts[K.a[k]])[0] for k in range(len(K))]); 
        same=np.sign(u)==np.sign(K.u0.values); K.loc[same,'s0']=K.s[same]; K.loc[same,'u0']=u[same]; K.loc[~same,'s1']=K.s[~same]; K.loc[~same,'u1']=u[~same]; K['s']=K.s0-K.u0*(K.s1-K.s0)/(K.u1-K.u0)
    Yk=run(np.outer(K.s.values,L1),ts); K['D']=[np.linalg.norm(bplane(Yk[k:k+1,K.a[k]],ts[K.a[k]])[0][0]) for k in range(len(K))]; K['score']=K.pref+20*K.D; K=K.sort_values(['i','score']).groupby('i').head(3).reset_index(drop=True)
    Zc=np.outer(K.s.values,L1); tc=ts[K.a.values].astype(float).copy(); act=K.D.values<0.12; dn=K.D.values.copy(); conv=np.zeros(len(K),bool); hh=np.full(len(K),1e-5)
    for it in range(14):
        ix=np.where(act&~conv)[0]
        if len(ix)==0: break
        ZZ=[]; 
        for k in ix: ZZ+=[Zc[k]]+[Zc[k]+hh[k]*V[:,m]*np.sqrt(w[m]) for m in (5,4,3,2)]
        tt=np.unique(tc[ix]); Yy=run(np.array(ZZ),tt)
        for n,k in enumerate(ix):
            a=np.searchsorted(tt,tc[k]); bb,ww,dt=bplane(Yy[5*n:5*n+5,a],tc[k]); e3=ww[0]/np.linalg.norm(ww[0]); e1=np.cross(e3,[0,0,1.0]); e1/=np.linalg.norm(e1); E=np.stack([e1,np.cross(e3,e1)]); b0=E@bb[0]; dn[k]=np.linalg.norm(b0); tc[k]+=np.clip(dt[0],-0.7,0.7)
            if dn[k]<1.0*RE_ and abs(dt[0])<0.02: conv[k]=True; continue
            J=np.stack([(E@(bb[1+m]-bb[0]))/hh[k] for m in range(4)],1); y=np.array([V[:,m]/np.sqrt(w[m])@Zc[k] for m in (5,4,3,2)])   # coordinates in units of sigma
            try: yn=J.T@np.linalg.solve(J@J.T,-b0+J@y)
            except Exception: act[k]=False; continue
            st=yn-y; f=min(1.0,0.6/max(np.linalg.norm(st),1e-12)); y=y+f*st; Zc[k]=sum(y[m]*V[:,c]*np.sqrt(w[c]) for m,c in enumerate((5,4,3,2)))
            hh[k]=np.clip(1e-2*RE_*50/max(np.linalg.norm(J,2),1e-12),1e-9,1e-3)
            if np.linalg.norm(y)>8: act[k]=False
    sol=[None]*len(v)
    for k in range(len(K)):
        if conv[k]:
            i=K.i[k]; c=chi(Zc[k])
            if abs(tc[k]-tv[i])<0.6 and (sol[i] is None or c<sol[i]['sig']): sol[i]=dict(z=Zc[k].copy(),sig=c,miss=dn[k]/RE_,t=tc[k])
    v['sol']=sol; return s,v,tot


def agrad(d):
    r=R[d]; s=np.sqrt(np.diag(r['cov'])); e,q0=r['el'][0],r['el'][1]; g=np.zeros(6); g[0]=q0/(1-e)**2; g[1]=1/(1-e); return g*s


def finalfit(d):
    sel=LFs[d][1]; ms=[MS[(d,q['key'])] for q in sel if (d,q['key']) in MS]; ms=[m for m in ms if np.isfinite(m['ra'])]; ms=sorted(ms,key=lambda m:m['jd'])
    jd=np.array([m['jd'] for m in ms]); ra=np.array([m['ra'] for m in ms]); de=np.array([m['dec'] for m in ms]); sx=np.array([np.sqrt(min(m['ex'],2)**2+min(m['ey'],2)**2+0.1**2+(0.02*min(m['L'],60))**2) for m in ms]); rt=np.array([m['rate'] for m in ms]); pa=np.array([m['pa'] for m in ms])
    # a careful place that ran off to a star falls back to the filter's place
    for i,m in enumerate(ms):
        q=[q for q in sel if q['key']==m['key']][0]; off=np.hypot((ra[i]-q['ra'])*np.cos(np.deg2rad(de[i]))*3600,(de[i]-q['dec'])*3600)
        if off>max(1.0,0.3*m['L']): ra[i],de[i],sx[i]=q['ra'],q['dec'],0.5+0.05*min(m['L'],30)
    return ms,fitorb(d,jd,ra,de,sx,rt,pa),(jd,ra,de,sx,rt,pa)


def tile2(m,px=150,half=None):
    z=m['cut']; h2=(z.shape[0]-1)//2; w=int(min(max(m['L']/0.2626/2+18,26),h2)) if half is None else min(half,h2); c=z[h2-w:h2+w+1,h2-w:h2+w+1]; s=max(1.0,(2*w+1)/px); g=gaussian_filter(np.nan_to_num(c),0.7+0.35*(s-1)); core=g[max(0,w-6):w+7,max(0,w-6):w+7]; hi=max(3.5,min(0.8*np.nanmax(core),40)); v=np.clip((g+1.3)/(hi+1.3),0,1)**0.75
    return Image.fromarray((v*255).astype(np.uint8)).transpose(Image.FLIP_TOP_BOTTOM).resize((px,px),Image.BILINEAR).convert('RGB')


def sheet3(ds,out,cols=10,px=150):
    L=[(d,q['key']) for d in ds for q in LFs[d][1] if (d,q['key']) in MS]; R0=(len(L)+cols-1)//cols; S=Image.new('RGB',(cols*(px+4),R0*(px+38)),(28,28,34)); dr=ImageDraw.Draw(S)
    for i,(d,k) in enumerate(L):
        m=MS[(d,k)]; x,y=(i%cols)*(px+4),(i//cols)*(px+38); S.paste(tile2(m,px),(x,y)); dr.text((x+2,y+px+1),d+'  '+k[4:10],fill=(255,255,255)); dr.text((x+2,y+px+12),'S/N %.0f  L %.1f"'%(m['sn'],m['L']),fill=(170,200,255)); dr.text((x+2,y+px+23),'len %.2f ang %+.0f ds %.0f'%(m.get('Lf',np.nan)/m['L'] if m['L']>0 else 0,m.get('dth',np.nan),m['dstar']),fill=(170,255,200))
    S.save(out); return len(L)


def obsset(d):
    a=mpc(d); 
    if a is None or len(a)==0: return None
    col={c.lower():c for c in a.columns}; a=a[a.stn.notna()&a.jd.notna()].copy(); 
    a['RA']=pd.to_numeric(a[col.get('ra','ra')],errors='coerce'); a['DE']=pd.to_numeric(a[col.get('dec','dec')],errors='coerce'); a=a[a.RA.notna()&a.DE.notna()]
    rs=pd.to_numeric(a[col['rmsra']],errors='coerce') if 'rmsra' in col else pd.Series(np.nan,index=a.index); rd=pd.to_numeric(a[col['rmsdec']],errors='coerce') if 'rmsdec' in col else pd.Series(np.nan,index=a.index)
    return a,rs,rd


def fitmpc(d,extra=None,nit=12):
    """our own least-squares orbit from the published observations, plus our places if given"""
    o,rs,rd=obsset(d); r=R[d]; sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); U=V*np.sqrt(np.clip(w,1e-28,None))   # columns: JPL's 1-sigma directions
    if 'deprecated' in o: 
        k=o.deprecated.isna()|(o.deprecated.astype(str).isin(['','None','nan'])); o,rs,rd=o[k],rs[k],rd[k]
    P=np.zeros((len(o),3)); T=np.zeros(len(o)); good=np.ones(len(o),bool)
    for c in o.stn.unique():
        ix=np.where((o.stn==c).values)[0]
        try: p,td=orb.site(c,o.jd.values[ix],codes,O); P[ix]=p; T[ix]=td
        except Exception: good[ix]=False
    ra=o.RA.values.astype(float); de=o.DE.values.astype(float); s1=np.clip(rs.values.astype(float),0.15,None); s2=np.clip(rd.values.astype(float),0.15,None); s1=np.where(np.isfinite(s1),s1,0.4); s2=np.where(np.isfinite(s2),s2,0.4); g=good; P,T,ra,de,s1,s2=P[g],T[g],ra[g],de[g],s1[g],s2[g]; tag=np.zeros(len(ra))
    if extra is not None:
        jd,ra2,de2,sx,rt,pa=extra; p,td=orb.site('W84',jd,codes,O); P=np.vstack([P,p]); T=np.r_[T,td]; ra=np.r_[ra,ra2]; de=np.r_[de,de2]; se=np.sqrt(sx**2+(rt/60*0.3)**2*0.5); s1=np.r_[s1,se]; s2=np.r_[s2,se]; tag=np.r_[tag,np.ones(len(jd))]
    c=np.cos(np.deg2rad(de)); y=np.zeros(6); wt=np.ones(2*len(ra)); 
    def pred(Z): 
        Y=O.prop(orb.elem2state(r['el']+np.atleast_2d(Z)@U.T*sd,r['epoch'],O),r['epoch'],T); a,b,_=orb.place(Y,None,P,O,T); return a,b
    h=np.full(6,0.05)
    for it in range(nit):
        Z=[y]+[y+sg*h[i]*np.eye(6)[i] for i in range(6) for sg in (1,-1)]; a,b=pred(np.array(Z)); n=len(ra); res=np.r_[((ra-a[0]+180)%360-180)*c*3600/s1,(de-b[0])*3600/s2]; J=np.empty((2*n,6))
        for i in range(6): J[:n,i]=((a[1+2*i]-a[2+2*i]+180)%360-180)*c*3600/(2*h[i])/s1; J[n:,i]=(b[1+2*i]-b[2+2*i])*3600/(2*h[i])/s2
        q=np.hypot(res[:n],res[n:]); ww=np.where(q>3,3/q,1.0); wt=np.r_[ww,ww]; W=np.sqrt(wt); H=(J*W[:,None]).T@(J*W[:,None]); dy=np.linalg.lstsq(J*W[:,None],res*W,rcond=1e-14)[0]; y=y+dy
        if np.abs(dy).max()<1e-3: break
    Cy=np.linalg.pinv(H,rcond=1e-15); a,b=pred(y); res=np.r_[((ra-a[0]+180)%360-180)*c*3600/s1,(de-b[0])*3600/s2]; n=len(ra); core=tag==0; rms=np.sqrt(np.average(res**2,weights=wt)); gz=agrad(d)@U; s0=np.sqrt(agrad(d)@Cn@agrad(d))
    return dict(y=y,Cy=Cy,shift=float(gz@y)/s0,width=float(np.sqrt(gz@Cy@gz))/s0*max(rms,0.5)/1.0,rms=float(rms),n=int(core.sum()),ours=res[np.r_[tag==1,tag==1]].reshape(2,-1) if extra is not None else None,max_y=float(np.abs(y).max()),it=it)


    def kk(sh,s1): return np.stack([np.abs(sg*sv-sh)/s1 for sg in (1,-1)])


    def up(sh,s1): return (np.exp(-0.5*((np.stack([sv,-sv])-sh)/s1)**2)/s1/np.exp(-0.5*sv**2)).max(0)


def fitv(d,extra=None,nit=15,st=0.3,drop=None):
    o,rs,rd=obsset(d); r=R[d]; sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); U=V*np.sqrt(np.clip(w,1e-28,None))
    if 'deprecated' in o: k=o.deprecated.isna()|(o.deprecated.astype(str).isin(['','None','nan'])); o=o[k]
    P=np.zeros((len(o),3)); T=np.zeros(len(o)); g=np.ones(len(o),bool)
    for c in o.stn.unique():
        ix=np.where((o.stn==c).values)[0]
        try: p,td=orb.site(c,o.jd.values[ix],codes,O); P[ix]=p; T[ix]=td
        except Exception: g[ix]=False
    nt=o.groupby(['stn',np.floor(o.jd)]).jd.transform('size').values; s=np.array([VW.get(c,1.0) for c in o.stn])*np.sqrt(np.maximum(nt/4,1)); ra=o.RA.values.astype(float)[g]; de=o.DE.values.astype(float)[g]; P,T,s=P[g],T[g],s[g]; tag=np.zeros(len(ra)); nm=o.stn.values[g]
    # errors in the direction of motion from the clock: 1 s for others, st for ours
    s1=s.copy(); s2=s.copy()
    if extra is not None:
        jd,ra2,de2,sx,rt,pa=extra; k=np.ones(len(jd),bool) if drop is None else ~np.isin(np.arange(len(jd)),drop); p,td=orb.site('W84',jd[k],codes,O); P=np.vstack([P,p]); T=np.r_[T,td]; ra=np.r_[ra,ra2[k]]; de=np.r_[de,de2[k]]; se=np.sqrt(sx[k]**2+(rt[k]/60*st)**2*0.5); s1=np.r_[s1,se]; s2=np.r_[s2,se]; tag=np.r_[tag,np.ones(k.sum())]
    c=np.cos(np.deg2rad(de)); y=np.zeros(6)
    def pred(Z): 
        Y=O.prop(orb.elem2state(r['el']+np.atleast_2d(Z)@U.T*sd,r['epoch'],O),r['epoch'],T); a,b,_=orb.place(Y,None,P,O,T); return a,b
    # motion for the clock error
    a,b=pred(y); Yd=O.prop(orb.elem2state(r['el'][None],r['epoch'],O),r['epoch'],T+0.5/1440); a2,b2,_=orb.place(Yd,None,P,O,T+0.5/1440); mu=np.hypot(((a2[0]-a[0]+180)%360-180)*c*3600,(b2[0]-b[0])*3600)*2/60  # "/s
    s1=np.where(tag==0,np.hypot(s1,mu*0.7*1.0),s1); s2=np.where(tag==0,np.hypot(s2,mu*0.7*1.0),s2)
    h=np.full(6,0.05); n=len(ra)
    for it in range(nit):
        Z=[y]+[y+sg*h[i]*np.eye(6)[i] for i in range(6) for sg in (1,-1)]; a,b=pred(np.array(Z)); res=np.r_[((ra-a[0]+180)%360-180)*c*3600/s1,(de-b[0])*3600/s2]; J=np.empty((2*n,6))
        for i in range(6): J[:n,i]=((a[1+2*i]-a[2+2*i]+180)%360-180)*c*3600/(2*h[i])/s1; J[n:,i]=(b[1+2*i]-b[2+2*i])*3600/(2*h[i])/s2
        q=np.hypot(res[:n],res[n:]); ww=np.where(q>3,(3/q)**2,1.0); W=np.sqrt(np.r_[ww,ww]); H=(J*W[:,None]).T@(J*W[:,None]); dy=np.linalg.lstsq(J*W[:,None],res*W,rcond=1e-14)[0]; y=y+dy
        if np.abs(dy).max()<1e-3: break
    Cy=np.linalg.pinv(H,rcond=1e-15); a,b=pred(y); rx=((ra-a[0]+180)%360-180)*c*3600; ry=(de-b[0])*3600; res=np.r_[rx/s1,ry/s2]; rms=np.sqrt(np.average(res**2,weights=np.r_[ww,ww])); gz=agrad(d)@U; s0=np.sqrt(agrad(d)@Cn@agrad(d)); ow=tag==1
    return dict(shift=float(gz@y)/s0,width=float(np.sqrt(gz@Cy@gz))/s0,rms=float(rms),n=int((tag==0).sum()),nout=int((q[tag==0]>3).sum()),orx=rx[ow],ory=ry[ow],osig=np.hypot(rx[ow]/s1[ow],ry[ow]/s2[ow]),y=y,Cy=Cy,U=U)


def vicheck(d,mode=2,maxvi=14):
    """hitting orbits for each of NASA's dates, then the hitting orbit that fits NASA's data and our places best"""
    try:
        s,v=getvi(d); r=R[d]
        if mode==2: s,v,tot=solvevi2(d,N=1600,maxvi=maxvi)
        elif mode==3: s,v,tot=solvevi2(d,N=6000,maxvi=maxvi,rt=1e-11)
        jd,ra,de,sx,rt,pa=FF[d][2]; I=FF[d][1]; sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); w=np.clip(w,1e-30,None); S=V*np.sqrt(w)   # z = S y, prior = |y|^2
        n=len(jd); Wi=[]
        for i in range(n): u=np.array([np.sin(pa[i]),np.cos(pa[i])]); Wi.append(np.linalg.inv(np.eye(2)*sx[i]**2+np.outer(u,u)*(rt[i]/60*0.3)**2))
        def res(Y):   # residuals (seen minus computed, arcsec) for many y
            A,B,_=predict(d,r['el']+(np.atleast_2d(Y)@S.T)*sd,jd); return np.stack([((ra-A+180)%360-180)*np.cos(np.deg2rad(de))*3600,(de-B)*3600],-1)
        def c2(rr): return float(sum(q@W@q for q,W in zip(rr,Wi)))
        out=[]
        for a,b,ip,x in zip(v.date,v.sv,v.ipf,v.sol):
            o=dict(date=a,nasa=float(b),ip=float(ip)); out.append(o)
            if x is None: continue
            y=np.linalg.solve(S,x['z']); t=x['t'] if 't' in x else vjd(a); rr=res(y)[0]; o.update(ours=x['sig'],off=[round(float(q),2) for q in np.hypot(*rr.T)],first=float(np.sqrt(max(y@y+c2(rr)-I['chi'],0)))); best=None
            for it in range(14):
                h=1e-3; rr0=res(np.vstack([y]+[y+h*e for e in np.eye(6)])); G=-np.stack([(rr0[1+m]-rr0[0])/h for m in range(6)],-1)   # d(computed)/dy
                hb=np.array([2e-4,2e-4,1e-4,1e-4,3e-5,1e-6]); hb=np.maximum(hb*0+1e-6,0); Y6=np.vstack([y]+[y+hb[m]*np.eye(6)[m] for m in range(6)])
                Z=O2.prop(orb.elem2state(r['el']+(Y6@S.T)*sd,r['epoch'],O2),r['epoch'],np.array([t]),rtol=1e-11,atol=1e-13)[:,0]
                bb,ww,dt=bplane(Z,t); e3=ww[0]/np.linalg.norm(ww[0]); e1=np.cross(e3,[0,0,1.0]); e1/=np.linalg.norm(e1); E=np.stack([e1,np.cross(e3,e1)]); b0=E@bb[0]; Jb=np.stack([(E@(bb[1+m]-bb[0]))/hb[m] for m in range(6)],1); t+=np.clip(dt[0],-0.5,0.5)
                miss=np.linalg.norm(b0)/RE_; ch=y@y+c2(rr0[0])
                if miss<3 and (best is None or ch<best[0]): best=(ch,y.copy(),miss,[round(float(q),2) for q in np.hypot(*rr0[0].T)])
                H=np.eye(6); gR=-y
                for i in range(n): H=H+G[i].T@Wi[i]@G[i]; gR=gR+G[i].T@Wi[i]@rr0[0][i]
                sc=1/np.linalg.norm(Jb,axis=1); KK=np.block([[H,(Jb*sc[:,None]).T],[Jb*sc[:,None],np.zeros((2,2))]]); st=np.linalg.solve(KK,np.concatenate([gR,-b0*sc]))[:6]
                f=min(1.0,0.5/max(np.linalg.norm(st),1e-12)) if it<11 else 1.0; y=y+f*st
                if np.linalg.norm(st)<1e-3 and miss<1.5: break
            if best: o.update(best=float(np.sqrt(max(best[0]-I['chi'],0))),prior=float(np.linalg.norm(best[1])),miss=float(best[2]),off2=best[3])
        return d,out
    except Exception as ex: return d,'x '+repr(ex)[:200]


def showvi(o):
    d,x=o
    if isinstance(x,str): print(d,x); return
    k=[q for q in x if 'ours' in q]; print('%s: %d of %d dates solved'%(d,len(k),len(x)))
    for q in k: print('   %s ip %.1e NASA %.2f ours %.2f | first %.1f best %s (prior %s, miss %s) off %s -> %s'%(q['date'],q['ip'],q['nasa'],q['ours'],q['first'],round(q.get('best',np.nan),1),round(q.get('prior',np.nan),2),round(q.get('miss',np.nan),2),q['off'][:4],q.get('off2',[])[:4]))


def vilin(d,N=1600,maxvi=25,rt=1e-11,deriv=1e-6):
    """distance (sigma) between the orbit after adding our places and the orbits that hit, on the target plane of each date"""
    try:
        s,v,tot=solvevi2(d,N=N,maxvi=maxvi,rt=rt); r=R[d]
        jd,ra,de,sx,rt_,pa=FF[d][2]; I=FF[d][1]; sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); w=np.clip(w,1e-30,None); S=V*np.sqrt(w); n=len(jd); Wi=[]
        for i in range(n): u=np.array([np.sin(pa[i]),np.cos(pa[i])]); Wi.append(np.linalg.inv(np.eye(2)*sx[i]**2+np.outer(u,u)*(rt_[i]/60*0.3)**2))
        def res(Y): A,B,_=predict(d,r['el']+(np.atleast_2d(Y)@S.T)*sd,jd); return np.stack([((ra-A+180)%360-180)*np.cos(np.deg2rad(de))*3600,(de-B)*3600],-1)
        # best orbit with our places: Gauss-Newton with NASA's orbit as the prior
        y=np.zeros(6)
        for it in range(8):
            h=1e-3; q=res(np.vstack([y]+[y+h*e for e in np.eye(6)])); G=-np.stack([(q[1+m]-q[0])/h for m in range(6)],-1); H=np.eye(6); g=-y
            for i in range(n): H=H+G[i].T@Wi[i]@G[i]; g=g+G[i].T@Wi[i]@q[0][i]
            st=np.linalg.solve(H,g); y=y+st
            if np.linalg.norm(st)<1e-4: break
        yh=y; C1=np.linalg.inv(H); chi1=float(yh@yh+sum(a@W@a for a,W in zip(res(yh)[0],Wi))); out=[]
        for a,b,ip,x in zip(v.date,v.sv,v.ipf,v.sol):
            o=dict(date=a,nasa=float(b),ip=float(ip)); out.append(o)
            if x is None: continue
            yv=np.linalg.solve(S,x['z']); t=x['t']; hb=np.full(6,deriv); Y7=np.vstack([yv]+[yv+hb[m]*np.eye(6)[m] for m in range(6)]); Z=O2.prop(orb.elem2state(r['el']+(Y7@S.T)*sd,r['epoch'],O2),r['epoch'],np.array([t]),rtol=1e-12,atol=1e-14)[:,0]
            bb,ww,dt=bplane(Z,t); e3=ww[0]/np.linalg.norm(ww[0]); e1=np.cross(e3,[0,0,1.0]); e1/=np.linalg.norm(e1); E=np.stack([e1,np.cross(e3,e1)]); Jb=np.stack([(E@(bb[1+m]-bb[0]))/hb[m] for m in range(6)],1)
            U,sv,Vt=np.linalg.svd(Jb,full_matrices=False); q1=Vt[0]                                    # the one combination of orbit numbers that decides the date
            d0=float(q1@yv); s1=float(np.sqrt(q1@C1@q1)); D=(q1@(yh-yv))/s1
            M=Jb@C1@Jb.T; dv=Jb@(yh-yv); two=float(np.sqrt(dv@np.linalg.solve(M,dv)))
            o.update(ours=x['sig'],off=[round(float(z),2) for z in np.hypot(*res(yv)[0].T)],before=abs(d0),after=float(abs(D)),after2=two,ratio=float(sv[0]/sv[1]),width=float(s1*sv[0]/RE_),miss=float(x['miss']))
        return d,dict(chi=chi1,vis=out)
    except Exception as ex: return d,'x '+repr(ex)[:200]


def finalfit2(d,verb=False):
    ms,ft,inp=finalfit(d); jd,ra,de,sx,rt,pa=[np.array(a,float) for a in inp]; keep=np.ones(len(jd),bool); why=['']*len(jd)
    bad=set(s2[(s2.des==d)&(s2.verdict=='something there')].key)
    if len(jd)-sum(m['key'] in bad for m in ms)>=1:
        for i,m in enumerate(ms):
            if m['key'] in bad: keep[i]=False; why[i]='something is there on another night'
    r=R[d]
    for it in range(4):
        q=[a[keep] for a in (jd,ra,de,sx,rt,pa)]; f=fitorb(d,*q)
        A,B,_=predict(d,f[0][None] if isinstance(f,tuple) else (r['el']+np.asarray(f['z'])*np.sqrt(np.diag(r['cov'])))[None],jd)
        ox=((ra-A[0]+180)%360-180)*np.cos(np.deg2rad(de))*3600; oy=(de-B[0])*3600; c=[]
        for i in range(len(jd)): u=np.array([np.sin(pa[i]),np.cos(pa[i])]); W=np.eye(2)*sx[i]**2+np.outer(u,u)*(rt[i]/60*0.3)**2; v=np.array([ox[i],oy[i]]); c.append(float(v@np.linalg.solve(W,v)))
        c=np.array(c)
        k=np.where(keep&(c>13))[0]
        if len(k)==0 or keep.sum()<3: break
        j=k[np.argmax(c[k])]; keep[j]=False; why[j]='does not fit (chi2 %.0f)'%c[j]
    return dict(ms=ms,fit=f,inp=tuple(a[keep] for a in (jd,ra,de,sx,rt,pa)),keep=keep,why=why,c=c,ox=ox,oy=oy)


def ff2w(d):
    try: return d,finalfit2(d)
    except Exception as ex: return d,'x '+repr(ex)[:150]


def verd(k):
    x=BTv.get(k,[])
    return 'there' if any(a[1] for a in x) else 'gone' if any(a[0] for a in x) else 'unclear' if x else ''


def mg(m):
    z=m.get('zp') or None
    if z is None or not np.isfinite(z): z=Z1.get('VR' if str(m['f'])[:2]=='VR' else str(m['f'])[:1],25.0)+2.5*np.log10(m['exp'])
    return float(z-2.5*np.log10(max(m['flux'],1)))


# vilinz: an earlier version of vilin4, see verdicts.py

def mpcobs(d):
    f=C+'mpc/'+d.replace(' ','_')+'.json'
    if not os.path.exists(f): return None
    return json.load(open(f))


def obsd(d):
    j=mpcobs(d); j=j[0] if isinstance(j,list) else j; q=j.get('ADES_DF') or []; T=[]
    for o in q:
        try: T.append((pd.Timestamp(o['obstime']).tz_localize(None).to_julian_date(),o['stn'],o.get('disc'),float(o['ra']) if o.get('ra') else np.nan,float(o['dec']) if o.get('dec') else np.nan))
        except Exception: pass
    return pd.DataFrame(T,columns=['jd','stn','disc','ra','dec']).sort_values('jd').reset_index(drop=True)


def sameframe(d,key):
    m=[m for m in F2[d]['ms'] if m['key']==key][0]; o=OB[d]; w=o[(o.stn=='W84')].copy()
    w['dt_s']=(w.jd-m['jd'])*86400; w['off']=np.hypot((w.ra-m['ra'])*np.cos(np.deg2rad(m['dec'])),w.dec-m['dec'])*3600; i=w.dt_s.abs().idxmin(); return round(w.dt_s[i],1),round(w.off[i],2)


def cutimg(d,key,size=168,fov=None,north=True,center=None,soft=0.75,hi=14.0,lo=-2.2):
    """negative picture around the asteroid: north up, east left, sky grey, stars dark"""
    m=[m for m in F2[d]['ms'] if m['key']==key][0]; IMC.clear(); I=ccdimg(key,int(m['hdu'])) if int(m['hdu'])>=0 else None
    if I is None: return None
    im,rms,bad,w=I['im'],I['rms'],I['bad'],I['w']; s=I['fwhm']/2.355*soft; c=np.where(bad,0,im/rms).astype(np.float32); wt=(~bad).astype(np.float32); G=gaussian_filter(c,s)/np.maximum(gaussian_filter(wt,s),0.05); ns=1/(2*np.sqrt(np.pi)*max(s,0.3)) if s>0.5 else 0.6
    G=G/ns; ra0,de0=center if center else (m['ra'],m['dec']); f=fov or float(np.clip(1.9*m['L'],24,130)); g=(np.arange(size)+0.5)/size-0.5
    X,Y=np.meshgrid(-g*f,-g*f)       # arcsec: east left, north up
    ra=ra0+X/3600/np.cos(np.deg2rad(de0)); de=de0+Y/3600; px,py=w.all_world2pix(np.c_[ra.ravel(),de.ravel()],0).T
    V=map_coordinates(G,[py,px],order=1,cval=np.nan).reshape(size,size); B=map_coordinates(wt,[py,px],order=0,cval=0).reshape(size,size); IMC.clear()
    v=np.arcsinh(np.clip(V,lo,hi*3)/2.0); a,b=np.arcsinh(lo/2.0),np.arcsinh(hi/2.0); q=1-np.clip((v-a)/(b-a),0,1); q=np.where(np.isfinite(V)&(B>0.5),q,np.nan)
    return dict(q=q.astype(np.float32),fov=f,L=m['L'],pa=m['pa'],sn=m['sn'],empty=float(np.mean(~np.isfinite(q))))

def cutw(a):
    try: return a,cutimg(*a)
    except Exception as ex: return a,'x '+repr(ex)[:120]


def sheet(items,cols,size=168,fn=None,q=72):
    r=int(np.ceil(len(items)/cols)); S=np.full((r*size,cols*size),0.86,np.float32)
    for i,k in enumerate(items):
        v=CU[k]; z=np.where(np.isfinite(v['q']),v['q'],0.86); y,x=divmod(i,cols); S[y*size:(y+1)*size,x*size:(x+1)*size]=z
    im=Image.fromarray(np.uint8(np.clip(S,0,1)*255)); 
    if fn: im.save(fn,quality=q,method=6) if fn.endswith('webp') else im.save(fn)
    return im


def coll():
    n=0
    for d,a in VR.items():
        if d in VZ or not a.ready(): continue
        try: VZ[d]=a.get(timeout=1)[1]; n+=1
        except Exception as ex: VZ[d]='x '+repr(ex)[:100]
    return n


def onedim(d,lo=0.80,hi=1.02):
    """how far each of NASA's dates now lies from the best orbit, in units of the new error; both signs unless the hitting orbit was found"""
    r=R[d]; f=F2[d]['fit']; e,q0=r['el'][0],r['el'][1]; gv=np.zeros(6); gv[0]=q0/(1-e)**2; gv[1]=1/(1-e); gs=gv*np.sqrt(np.diag(r['cov'])); a=float(gs@f['z'])/f['sa0']; s=f['sa1']/f['sa0']; s_,v=getvi(d); out=[]
    sol={q['date']:q for q in (VZ[d]['vis'] if isinstance(VZ.get(d),dict) else []) if 'after' in q}
    for q in v.to_dict('records'):
        x=pd.to_numeric(q['sigma_vi'],errors='coerce'); x=float(x) if np.isfinite(x) else np.nan
        dd=[]; 
        for sg in (1,-1):
            l,h=sorted((sg*lo*x,sg*hi*x)); dd.append(0.0 if l<=a<=h else min(abs(a-l),abs(a-h))/s)
        out.append(dict(date=q['date'],ip=float(q['ip']),nasa=x,plus=dd[0],minus=dd[1],lo=min(dd),solved=sol[q['date']]['after'] if q['date'] in sol else np.nan,off=sol[q['date']]['off'] if q['date'] in sol else None))
    return a,s,pd.DataFrame(out)


# vilin3: an earlier version of vilin4, see verdicts.py

def coll3():
    for d,a in VR3.items():
        if d in V3 or not a.ready(): continue
        try: V3[d]=a.get(timeout=1)[1]
        except Exception as ex: V3[d]='x '+repr(ex)[:100]


def show3(d,k=12):
    o=V3[d]
    if isinstance(o,str): print(d,o); return
    q=[x for x in o['vis'] if 'after' in x]; print('%s: %d of %d solved, gain %.1f'%(d,len(q),len(o['vis']),F2[d]['fit']['sa0']/F2[d]['fit']['sa1']))
    for x in q[:k]: print('   %s NASA %.1e (ours before %.1e) sig %.2f/%.2f | now %.1f (2-way %.1f) odds x %.2g -> %.1e | v %.1f off %s'%(x['date'],x['ip'],x['ipcalc'],x['nasa'],x['ours'],x['after'],x['after2'],x['ipratio'],x['ip']*x['ipratio'],x['vinf'],x['off'][:3]))


def field(d,key,W=1600,H=1000,fov=420.0,soft=0.7,lo=-2.0,hi=30.0,center=None,dx=0.0,dy=0.0,rot=0.0):
    """a wide negative around the asteroid, north up; dx, dy move the asteroid off the middle (fraction of the width)"""
    m=[m for m in F2[d]['ms'] if m['key']==key][0]; IMC.clear(); I=ccdimg(key,FB[int(m['hdu'])]); im,rms,bad,w=I['im'],I['rms'],I['bad'],I['w']; s=max(I['fwhm']/2.355*soft,0.6); c=np.where(bad,0,im/rms).astype(np.float32); wt=(~bad).astype(np.float32); G=gaussian_filter(c,s)/np.maximum(gaussian_filter(wt,s),0.05)*(2*np.sqrt(np.pi)*s)
    ra0,de0=center or (m['ra'],m['dec']); p=fov/W; gx=(np.arange(W)+0.5-W/2)*p-dx*fov; gy=(np.arange(H)+0.5-H/2)*p-dy*fov; X,Y=np.meshgrid(-gx,-gy)
    cr,sr=np.cos(np.deg2rad(rot)),np.sin(np.deg2rad(rot)); X,Y=X*cr-Y*sr,X*sr+Y*cr
    ra=ra0+X/3600/np.cos(np.deg2rad(de0)); de=de0+Y/3600; px,py=w.all_world2pix(np.c_[ra.ravel(),de.ravel()],0).T; V=map_coordinates(G,[py,px],order=1,cval=np.nan).reshape(H,W); B=map_coordinates(wt,[py,px],order=0,cval=0).reshape(H,W); IMC.clear()
    v=np.arcsinh(np.nan_to_num(np.clip(V,lo,hi*3))/2.0); a,b=np.arcsinh(lo/2.0),np.arcsinh(hi/2.0); q=1-np.clip((v-a)/(b-a),0,1); q=np.where(np.isfinite(V)&(B>0.5),q,0.80); return q,m


# vilin4: see verdicts.py

def tone(V,B=None,k=4.0,lo=-2.0,hi=30.0,blank=None):
    v=np.arcsinh(np.nan_to_num(np.clip(V,lo,hi*3),nan=0)/k); a,b=np.arcsinh(lo/k),np.arcsinh(hi/k); q=1-np.clip((v-a)/(b-a),0,1); q0=1-(0-a)/(b-a)
    if B is not None: q=np.where(B,q,q0 if blank is None else blank)
    return np.uint8(np.clip(INK+q[...,None]*(PAP-INK),0,255)),q0


def rawfield(key,hdu,ra0,de0,W,H,fov,soft=1.0,dx=0.,dy=0.,rot=0.):
    IMC.clear(); I=ccdimg(key,FB[int(hdu)]); im,rms,bad,w=I['im'],I['rms'],I['bad'],I['w']; s=max(I['fwhm']/2.355*soft,0.6); c=np.where(bad,0,im/rms).astype(np.float32); wt=(~bad).astype(np.float32); G=gaussian_filter(c,s)/np.maximum(gaussian_filter(wt,s),0.05)*(2*np.sqrt(np.pi)*s)
    p=fov/W; gx=(np.arange(W)+0.5-W/2)*p-dx*fov; gy=(np.arange(H)+0.5-H/2)*p-dy*fov; X,Y=np.meshgrid(-gx,-gy); cr,sr=np.cos(np.deg2rad(rot)),np.sin(np.deg2rad(rot)); X,Y=X*cr-Y*sr,X*sr+Y*cr
    ra=ra0+X/3600/np.cos(np.deg2rad(de0)); de=de0+Y/3600; px,py=w.all_world2pix(np.c_[ra.ravel(),de.ravel()],0).T; V=map_coordinates(G,[py,px],order=1,cval=np.nan).reshape(H,W); B=map_coordinates(wt,[py,px],order=0,cval=0).reshape(H,W)>0.5; IMC.clear(); return V.astype(np.float32),B&np.isfinite(V)


def rawcut(a):
    d,key=a
    try:
        m=[m for m in F2[d]['ms'] if m['key']==key][0]; f=float(np.clip(1.9*m['L'],24,min(1.25*m['L']+60,700))) if m['L']<520 else 640.0; V,B=rawfield(key,m['hdu'],m['ra'],m['dec'],168,168,f,soft=0.85 if f<60 else 1.0); return a,dict(V=V,B=B,fov=f,L=float(m['L']),pa=float(m['pa']),sn=float(m['sn']))
    except Exception as ex: return a,'x '+repr(ex)[:100]


def cell(v,hi=None):
    f=v['fov']; h=hi or (12 if f<60 else 22); return tone(v['V'],v['B'],k=2.6 if f<60 else 3.4,hi=h)[0]


def sprite(keys,cols,fn,size=168,q=70):
    r=int(np.ceil(len(keys)/cols)); S=np.zeros((r*size,cols*size,3),np.uint8); S[:]=np.uint8([213,212,206])
    for i,k in enumerate(keys): y,x=divmod(i,cols); S[y*size:(y+1)*size,x*size:(x+1)*size]=cell(RC[k])
    Image.fromarray(S).save(fn,quality=q,method=6); print(fn,S.shape,round(os.path.getsize(fn)/1e3),'kB'); return S


def ownchk(d):
    try: q=fitv(d,extra=tuple(np.array(z,float) for z in F2[d]['inp'])); q0=fitv(d); return d,dict(shift=q['shift'],width=q['width'],rms=q['rms'],osig=[round(float(x),2) for x in q['osig']],sh0=q0['shift'],w0=q0['width'],n=q['n'],nout=q['nout'])
    except Exception as ex: return d,'x '+repr(ex)[:150]


def dates(d):
    r=R[d]; f=F2[d]['fit']; gs=agrad(d); a1=float(gs@f['z'])/f['sa0']; s1=f['sa1']/f['sa0']; oc=OC.get(d); a2,s2_=(oc['shift'],oc['width']) if isinstance(oc,dict) else (np.nan,np.nan); v=getvi(d)[1]; sol={q['date']:q for q in (V3[d]['vis'] if isinstance(V3.get(d),dict) else []) if 'after' in q and 0.55<abs(q['before'])/max(q['nasa'],0.05)<1.15}; out=[]
    for q in v.to_dict('records'):
        x=pd.to_numeric(q['sigma_vi'],errors='coerce'); x=float(x) if np.isfinite(x) else np.nan
        if q['date'] in sol:
            b=sol[q['date']]['before']; cand=min((1,-1),key=lambda g:abs(abs(g*b-a1)/s1-sol[q['date']]['after'])); pos=[cand*b]; d1=sol[q['date']]['after']; how='solved'
        else: pos=[sg*k*x for sg in (1,-1) for k in np.linspace(0.72,1.02,7)]; d1=min(abs(p-a1)/s1 for p in pos); how='both sides'
        d2=min(abs(p-a2)/s2_ for p in pos) if np.isfinite(a2) else np.nan
        out.append(dict(des=d,date=q['date'],ip=float(q['ip']),nasa=x,how=how,pos=pos[0] if how=='solved' else np.nan,d1=d1,d2=d2,off=sol[q['date']]['off'] if q['date'] in sol else None,ipr=sol[q['date']]['ipratio'] if q['date'] in sol else np.nan))
    return pd.DataFrame(out)


def edge(m): return min(m['fx'],2047-m['fx'],m['fy'],4095-m['fy'])


def a_of(d): r=R[d]; f=F2[d]['fit']; return float(agrad(d)@f['z'])/f['sa0'], f['sa1']/f['sa0']


def dates2(d):
    a1,s1=a_of(d); oc=OC.get(d); a2,s2_=(oc['shift'],oc['width']) if isinstance(oc,dict) else (np.nan,np.nan); out=[]
    for q in getvi(d)[1].to_dict('records'):
        x=pd.to_numeric(q['sigma_vi'],errors='coerce'); x=float(x) if np.isfinite(x) else np.nan; k=(d,q['date'],round(x,3) if np.isfinite(x) else x); p=POS.get(k)
        pos=[p[0]] if p else [sg*c*x for sg in (1,-1) for c in np.linspace(0.72,1.02,13)]
        out.append(dict(des=d,date=q['date'],ip=float(q['ip']),nasa=x,how='found' if p else 'both sides',pos=pos[0] if p else np.nan,d1=min(abs(z-a1)/s1 for z in pos),d2=min(abs(z-a2)/s2_ for z in pos) if np.isfinite(a2) else np.nan,off=p[1] if p else None,ipr=p[2] if p else np.nan,ipc=p[3] if p else np.nan))
    return pd.DataFrame(out)


def disc(d): o=OB[d]; q=o[o.disc=='*']; return (q.jd.iloc[0],q.stn.iloc[0]) if len(q) else (o.jd.iloc[0],o.stn.iloc[0])

