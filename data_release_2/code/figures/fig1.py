"""Figure 1: the trail of GD 300."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+'/../search')
from tmpl import field,G,np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.patches import Circle
import glob as _glob, pathlib
_plugins = os.environ.get("CS_PLUGINS") or os.environ.get("HOME", "") + "/.claude/plugins/synced/*"
try:
    _h=[f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f)]
    exec(pathlib.Path(max(_h, key=os.path.getctime)).read_text(encoding="utf-8"))
except Exception as e:
    print("figure helpers not loaded",e); apply_figure_style=lambda **k:None; panel_letter=check_figure=lambda *a,**k:None
apply_figure_style(sizes=(9,8,7))
HP=HERE+'/'; S=(148.83058,51.61596); PM=np.array([-74.961,-97.442]); mu=np.hypot(*PM); u=-PM/mu
fig=plt.figure(figsize=(7.0,6.5)); gs=fig.add_gridspec(2,2,height_ratios=(1.12,1),hspace=.32,wspace=.30,left=.08,right=.965,top=.95,bottom=.075)
half=27.5; cx,cy=5.,5.; ra0=S[0]+cx/60/np.cos(np.radians(S[1])); de0=S[1]+cy/60; n=int(2*half/.86); a=field('oiii',ra0,de0,half,n); b=np.where(np.isfinite(a),a,np.nanmedian(a)); b=G(b,1.5)-np.nanmedian(a)
ext=(half+cx,-half+cx,-half+cy,half+cy)
def path(ax,c):
    L=26; ax.plot([0,u[0]*L],[0,u[1]*L],c=c,lw=.9,ls=(0,(4,3)),zorder=4); ax.plot(0,0,'o',mfc='none',mec=c,ms=7,mew=1.2,zorder=5)
    for yr in (5000,10000): d=mu*yr/6e4; ax.plot([d*u[0]-1.1*u[1],d*u[0]+1.1*u[1]],[d*u[1]+1.1*u[0],d*u[1]-1.1*u[0]],c=c,lw=1.); ax.text(d*u[0]+1.6,d*u[1]+.6,f'{yr:,} years ago',color=c,fontsize=7,ha='right',va='center')
    ax.annotate('',xy=(-u[0]*9,-u[1]*9),xytext=(-u[0]*2.2,-u[1]*2.2),arrowprops=dict(arrowstyle='-|>',color=c,lw=1.1)); ax.text(-u[0]*9-.4,-u[1]*9-.6,'motion',color=c,fontsize=7,ha='center',va='top')
    ax.text(2.2,-2.6,'GD 300',color=c,fontsize=8,ha='right',va='top')
    ax.set_xlim(ext[0],ext[1]); ax.set_ylim(ext[2],ext[3]); ax.set_xlabel('East of the star (arcmin)'); ax.set_ylabel('North of the star (arcmin)')
ax=fig.add_subplot(gs[0,0]); im=ax.imshow(b,extent=ext,cmap='gray_r',vmin=-.18,vmax=.85,aspect='equal',interpolation='bilinear'); path(ax,'#C1272D'); ax.set_title('Oxygen light in the picture',fontsize=9,loc='left'); panel_letter(ax,'a',dx=-.13)
pc=1/587.*206265/60; ax.plot([-12,-12-pc],[28.3,28.3],c='k',lw=2); ax.text(-12-pc/2,29.1,'1 parsec',ha='center',va='bottom',fontsize=7)
ax=fig.add_subplot(gs[0,1]); C=np.array([[float(x) for x in s.split(',')] for s in open(HP+'data/gd300_cells.txt').read().split()]); M=np.full((13,13),np.nan)
for i,j,v,k in C: M[int(j)+6,int(i)+6]=v
cm=plt.get_cmap('PuOr_r').copy(); cm.set_bad('#E6E6E6'); im=ax.imshow(M[:,::-1],extent=(32.5,-32.5,32.5,-32.5)[0:2]+(-32.5,32.5),origin='lower',cmap=cm,vmin=-1.4,vmax=1.4,aspect='equal'); path(ax,'#111111'); ax.set_title('Oxygen light in spectra of other targets',fontsize=9,loc='left'); panel_letter(ax,'b',dx=-.13)
cb=fig.colorbar(im,ax=ax,fraction=.045,pad=.02); cb.set_label('5007 Å line (rayleighs)',fontsize=8); cb.set_ticks([-1,-.5,0,.5,1])
ax=fig.add_subplot(gs[1,0]); P=[(-20,-.03,.13),(-15,-.04,.11),(-10,.06,.15),(-5,.55,.13),(0,1.41,.12),(5,1.15,.14),(10,1.08,.15),(15,.17,.14),(20,-.33,.14),(25,-.02,.06),(30,.09,.08),(35,.20,.14)]
x=np.array([p[0]+2.5 for p in P]); y=np.array([p[1] for p in P]); e=np.array([p[2] for p in P]); ax.axhline(0,c='.75',lw=.8); ax.axvline(0,c='#C1272D',lw=.9,ls=(0,(4,3))); ax.errorbar(x,y,yerr=e,xerr=2.5,fmt='o',c='#1F4E79',ms=4.5,lw=1.1); ax.set_xlabel('Distance behind the star along its way (arcmin)'); ax.set_ylabel('5007 Å line (rayleighs)'); ax.set_xlim(-22,42); ax.set_ylim(-.6,1.7); ax.text(-1.,1.55,'star',color='#C1272D',fontsize=7,ha='right'); ax.text(-20.5,.42,'ahead',fontsize=7); ax.text(27,.42,'behind',fontsize=7)
t=ax.secondary_xaxis('top',functions=(lambda q:q*6e4/mu/1e3,lambda q:q*mu/6e4*1e3)); t.set_xlabel('Thousand years since the star passed',fontsize=8); t.tick_params(labelsize=7); t.set_xticks([0,5,10,15,20]); panel_letter(ax,'c',dx=-.13)
q=np.array([[float(z) for z in s.split(':')] for s in open(HP+'data/gd300_spectrum.txt').read().split()]); g2=gs[1,1].subgridspec(1,3,width_ratios=(1.35,.85,.62),wspace=.10)
for k,(lo,hi,L) in enumerate(((4930,5037,((4960.3,'[O III]\n4959'),(5008.2,'[O III]\n5007'))),(6538,6605,((6564.6,'Hα'),(6585.3,'[N II]'))),(6702,6748,((6718.3,'[S II]'),(6732.7,''))))):
    ax=fig.add_subplot(g2[k]); m=(q[:,0]>lo)&(q[:,0]<hi); 
    for l0,nm in L: ax.axvline(l0,c='.8',lw=.8,zorder=0); ax.text(l0-(3 if k==0 and l0<5000 else 0),(.125 if (k==0 and l0<5000) else .287 if k==0 else .085),nm,fontsize=7,ha='center',va='bottom')
    ax.axhline(0,c='.75',lw=.8); ax.step(q[m,0],q[m,1]/100,where='mid',c='#1F4E79',lw=1.1); ax.set_xlim(lo,hi); ax.set_ylim(-.06,.335); ax.tick_params(labelsize=7)
    if k: ax.set_yticklabels([]); ax.spines['left'].set_visible(False); ax.tick_params(left=False)
    else: ax.set_ylabel('Trail minus surroundings\n(10$^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$ arcsec$^{-2}$)',fontsize=8); panel_letter(ax,'d',dx=-.62)
    ax.set_xticks({0:[4940,4980,5020],1:[6550,6590],2:[6710,6740]}[k]); 
    if k==1: ax.set_xlabel('Wavelength in vacuum (Å)')
# Shows: ...
fig.savefig('fig1.png',dpi=300); check_figure(fig,'fig1.png',final_width_in=7.2,min_pt=6.9)
