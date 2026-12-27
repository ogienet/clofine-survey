"""How the orbits that hit were computed, and how the verdicts were given: the code of the survey's first round, as it ran on December 24 and 25, 2026.

Like functions.py it was written for one running notebook and does not run on its own. It expects the functions there and these tables:
R (NASA's orbit and errors for each asteroid), F2 (the orbit after our places were added), FZ (the places), O and O2 (the planets), RE_ (radius of the Earth in au),
firm (the finds), risk (the asteroids whose orbit became at least 1.2 times sharper).

  vilin    for each of NASA's possible impacts: find the orbit that hits (solvevi2 in functions.py), project the orbit after our places onto the target plane of that date,
           and measure how far the two lie apart
  vilin4   the version whose results count: vilin with finer steps for the derivatives, and with the ratio of the odds before and after
  verdicts where the hitting orbit was found, it is used; elsewhere it is put on either side of NASA's best orbit, at 0.72 to 1.02 times NASA's distance
"""

def vilin(d,N=1600,maxvi=25,rt=1e-11,deriv=1e-6):
    """distance (sigma) between the orbit after adding our places and the orbits that hit, on the target plane of each date"""
    try:
        s,v,tot=solvevi2(d,N=N,maxvi=maxvi,rt=rt); r=R[d]
        jd,ra,de,sx,rt_,pa=FZ[d][2]; I=FZ[d][1]; sd=np.sqrt(np.diag(r['cov'])); Cn=r['cov']/np.outer(sd,sd); w,V=np.linalg.eigh(Cn); w=np.clip(w,1e-30,None); S=V*np.sqrt(w); n=len(jd); Wi=[]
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
            yv=np.linalg.solve(S,x['z']); t=x['t']
            def bpl(hv):
                Y7=np.vstack([yv]+[yv+sg*hv[m]*np.eye(6)[m] for m in range(6) for sg in (1,-1)]); Z=O2.prop(orb.elem2state(r['el']+(Y7@S.T)*sd,r['epoch'],O2),r['epoch'],np.array([t]),rtol=1e-12,atol=1e-14)[:,0]
                bb,ww,dt=bplane(Z,t); e3=ww[0]/np.linalg.norm(ww[0]); e1=np.cross(e3,[0,0,1.0]); e1/=np.linalg.norm(e1); E=np.stack([e1,np.cross(e3,e1)]); return np.stack([(E@(bb[1+2*m]-bb[2+2*m]))/(2*hv[m]) for m in range(6)],1),ww
            hv=np.array([1e-2]*5+[1e-6])
            for ps in range(3):
                Jb,ww=bpl(hv); hv=np.clip(20*RE_/np.maximum(np.linalg.norm(Jb,axis=0),1e-30),1e-9,3e-2)
            U,sv,Vt=np.linalg.svd(Jb,full_matrices=False); q1=Vt[0]                                    # the one combination of orbit numbers that decides the date
            d0=float(q1@yv); s1=float(np.sqrt(q1@C1@q1)); D=(q1@(yh-yv))/s1
            M=Jb@C1@Jb.T; dv=Jb@(yh-yv); two=float(np.sqrt(dv@np.linalg.solve(M,dv)))
            M0=Jb@Jb.T; d0v=-Jb@yv; two0=float(np.sqrt(d0v@np.linalg.solve(M0,d0v))); lr=-0.5*(two**2-two0**2)+0.5*(np.linalg.slogdet(M0)[1]-np.linalg.slogdet(M)[1]); vinf=float(np.linalg.norm(ww[0]))*149597870.7/86400; be=RE_*np.sqrt(1+11.186**2/vinf**2); ipc=float(np.pi*be**2*np.exp(-0.5*two0**2)/(2*np.pi*np.sqrt(np.linalg.det(M0))))
            o.update(ours=x['sig'],off=[round(float(z),2) for z in np.hypot(*res(yv)[0].T)],before=abs(d0),after=float(abs(D)),after2=two,ratio=float(sv[0]/sv[1]),width=float(s1*sv[0]/RE_),miss=float(x['miss']),ipratio=float(np.exp(np.clip(lr,-700,50))),ipcalc=ipc,vinf=vinf,av=float(np.sign(yv[-1])*abs(yv[-1])),a1=float(yh[-1]))
        return d,dict(chi=chi1,vis=out)
    except Exception as ex: return d,'x '+repr(ex)[:200]
vilin4=vilin

# the hitting orbits that were found (V3 holds what vilin4 returned for 35 asteroids)
POS={}
for d in firm.des:
    if not isinstance(V3.get(d),dict): continue
    a1,s1=a_of(d)
    for q in V3[d]['vis']:
        if 'after' in q and 0.55<abs(q['before'])/max(q['nasa'],0.05)<1.15:
            b=q['before']; g=min((1,-1),key=lambda g:abs(abs(g*b-a1)/s1-q['after'])); POS[(d,q['date'],round(q['nasa'],3))]=(g*b,q['off'],q['ipratio'],q['ipcalc'])

# ownchk in functions.py is the second calculation: our own fit to all published sightings, with and without our places

# the verdicts. dates2 is in functions.py; d1 and d2 are the distances in the first and the second calculation; entries that NASA itself puts 5 or more of its errors away are left as they are
D0=pd.concat([dates2(d) for d in risk],ignore_index=True); need=[d for d in D0[(D0.d1>4.5)&(D0.nasa<5)].des.unique() if d not in OC]; print('own orbits for',need)
with mp.get_context('fork').Pool(6,maxtasksperchild=2) as P: OC.update(dict(P.imap_unordered(ownchk,need)))
DT=pd.concat([dates2(d) for d in risk],ignore_index=True)
DT['cls']=np.where((DT.nasa<5)&(DT.d1>5)&(DT.d2>4),'out',np.where((DT.nasa<5)&(DT.d1>5)&(DT.d2>3),'probably','stays'))
