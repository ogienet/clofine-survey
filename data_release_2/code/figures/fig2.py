"""Figure 2: the oxygen pictures of all finds."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE+'/../search',HERE]
from tmpl import field,G,np,json; from finds import F
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.patches import Ellipse
import glob as _glob, pathlib
_plugins=os.environ.get("CS_PLUGINS") or os.environ.get("HOME","")+"/.claude/plugins/synced/*"
try: exec(pathlib.Path(max([f for f in _glob.glob(_plugins+"/claude-science*/skills/sci-core-figure-style/kernel.py")],key=os.path.getctime)).read_text(encoding="utf-8"))
except Exception as e: print('helpers not loaded'); apply_figure_style=lambda **k:None; check_figure=lambda *a,**k:None
apply_figure_style(sizes=(8,7.5,7)); T=json.load(open('templates.json')); T.update(json.load(open('templates2.json')))
fig,ax=plt.subplots(4,5,figsize=(7.0,6.35)); fig.subplots_adjust(left=.005,right=.995,top=.965,bottom=.005,wspace=.04,hspace=.17)
for a,(no,k,nm,star,ty,tk,sra,sde,plx,pr,pd) in zip(ax.ravel(),F):
    t=T[k]; D=np.radians(t['dec']); cra,cde=t['ra']+t['x']/60/np.cos(D),t['dec']+t['y']/60; sx,sy=(sra-cra)*np.cos(D)*60,(sde-cde)*60; h=max(2.6*t['s1'],1.35*np.hypot(sx,sy)+4,22); n=int(2*h/.86); f=field('oiii',cra,cde,h,n); ok=np.isfinite(f); b=np.where(ok,f,np.nanmedian(f)); sm=max(1.6,t['s2']/.86*.22); b=G(b,sm); m=np.median(b); s=1.4826*np.median(abs(b-m)); hi=max(np.percentile(b,99.7),m+5*s)
    a.imshow(b,extent=(h,-h,-h,h),cmap='gray_r',vmin=m-1.6*s,vmax=hi,interpolation='bilinear'); a.set_xlim(h,-h); a.set_ylim(-h,h); a.plot(sx,sy,'o',mfc='none',mec='#C1272D',ms=5,mew=1.1)
    if pr is not None and np.hypot(pr,pd)>3: u=np.array([pr,pd])/np.hypot(pr,pd); a.annotate('',xy=(sx+u[0]*h*.33,sy+u[1]*h*.33),xytext=(sx+u[0]*h*.07,sy+u[1]*h*.07),arrowprops=dict(arrowstyle='-|>',color='#C1272D',lw=.9,mutation_scale=7,shrinkA=0,shrinkB=0))
    L=10 if h<45 else 20; a.plot([-h*.92,-h*.92+L],[-h*.88]*2,c='k',lw=1.6); a.text(-h*.92+L/2,-h*.84,f"{L}′",fontsize=7,ha='center',va='bottom',bbox=dict(fc='w',ec='none',alpha=.65,pad=.6)); a.set_xticks([]); a.set_yticks([]); 
    for sp in a.spines.values(): sp.set_visible(True); sp.set_linewidth(.5); sp.set_color('.6')
    a.set_title(f"N{no}  {nm}",fontsize=7.5,loc='left',pad=2.5)
k=ax.ravel()[19]; k.set_axis_off(); k.set_xlim(0,1); k.set_ylim(0,1); k.plot(.12,.80,'o',mfc='none',mec='#C1272D',ms=5,mew=1.1); k.text(.24,.80,'the star that\nmay light the gas',fontsize=7,va='center')
k.annotate('',xy=(.19,.62),xytext=(.03,.50),arrowprops=dict(arrowstyle='-|>',color='#C1272D',lw=.9,mutation_scale=7,shrinkA=0,shrinkB=0)); k.text(.24,.56,'its way across\nthe sky',fontsize=7,va='center'); k.text(.03,.30,'North is up, east is left.\nDark: light of oxygen.',fontsize=7,va='center')
fig.savefig('fig2.png',dpi=300); check_figure(fig,'fig2.png',final_width_in=7.2,min_pt=6.9)
