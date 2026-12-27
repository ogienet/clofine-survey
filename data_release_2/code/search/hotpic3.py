"""Oxygen light around all blue Gaia stars above the white dwarf sequence (Culpan et al. 2022, BP-RP below -0.30): centred glows, and strips along the way that the star came."""
import numpy as np,pandas as pd; from concurrent.futures import ProcessPoolExecutor; import hotpic as h, trailpic as tr
h.N=141; h.HALF=62.; dd=np.linspace(-62,62,141); X0,Y0=np.meshgrid(-dd,dd[::-1]); R0=np.hypot(X0,Y0)
def strip(a,pa,L=14.,w=3.5):
    u=X0*np.sin(pa)+Y0*np.cos(pa); v=X0*np.cos(pa)-Y0*np.sin(pa); m=(u>1)&(u<L)&(abs(v)<w); b=((u>1)&(u<L)&(abs(v)>8)&(abs(v)<14))|((u>-L)&(u<-1)&(abs(v)<w))|((u>L+5)&(u<L+12)&(abs(v)<6)); return np.nanmean(a[m])-np.nanmedian(a[b])
def one(q):
    i,ra,de,pr,pd_=q; h.XX,h.YY,h.RR=X0,Y0,R0; a=h.cutout('oiii',ra,de)
    if np.isfinite(a).mean()<.6: return [i]+[np.nan]*35
    c=h.meas(a); s=np.array([h.meas(a,x,y) for x,y in h.OFFS]); e=list(1.4826*np.nanmedian(abs(s-np.nanmedian(s,0)),0)); b=h.cutout('ha',ra,de); ch=h.meas(b)
    pa=np.arctan2(-pr,-pd_); back=strip(a,pa); al=[strip(a,k) for k in np.radians(np.arange(0,360,15))]; return [i]+c+e+ch+[back]+al+[1.4826*np.nanmedian(abs(a-np.nanmedian(a)))]
if __name__=='__main__':
    D=pd.read_pickle('hotsd.pkl'); D=D[(D['BP-RP']<-.30)&(D.DE_ICRS>-20)&(abs(D.GLAT)>8)].reset_index(drop=True); D['ra']=D.RA_ICRS; D['dec']=D.DE_ICRS; t,_,_=h.sky2pix(3,D.ra.values,D.dec.values); o=np.argsort(t); print(len(D),flush=True)
    with ProcessPoolExecutor(2) as x: R=list(x.map(one,[(i,D.ra[i],D.dec[i],D.pmRA[i],D.pmDE[i]) for i in o],chunksize=300))
    B=pd.DataFrame(R,columns=['i','o4','o7','o11','eo4','eo7','eo11','h4','h7','h11','back']+[f'd{k}' for k in range(0,360,15)]+['s']).set_index('i').sort_index(); D.join(B).to_pickle('hotpic3.pkl'); print('done')
