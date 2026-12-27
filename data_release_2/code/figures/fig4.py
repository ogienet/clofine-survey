"""Figure 4: mean spectrum of fifteen glows; where the glows lie seen from their stars."""
import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; exec(open('helpers.py').read()); apply_figure_style(sizes=(9,8,7))
from finds import F,C
P={int(l.split()[0]):np.array(l.split()[1:],float) for l in open('data/mean15.txt')}
fig=plt.figure(figsize=(6.5,2.75)); gs=fig.add_gridspec(1,2,width_ratios=(1.7,1),wspace=.27,left=.085,right=.985,top=.88,bottom=.165); g=gs[0].subgridspec(1,3,width_ratios=(.62,1.45,1.55),wspace=.07)
W=(((3706,3752),((3728.5,'[O II]\n3727'),)),((4846,5024),((4862.7,'Hβ'),(4960.3,'[O III]\n4959'),(5008.2,'[O III]\n5007'))),((6536,6748),((6564.6,'Hα'),(6585.3,'[N II]\n6583'),(6725.,'[S II]\n6716, 6731'))))
top={3728.5:.150,4862.7:.072,4960.3:.068,5008.2:.150,6564.6:.075,6585.3:.054,6725.:.040}
for k,(((lo,hi),L),s) in enumerate(zip(W,P)):
    x=fig.add_subplot(g[k]); y=P[s]/1e3/10; w=s+.5+np.arange(len(y)); m=(w>lo)&(w<hi); x.axhline(0,c='.78',lw=.8,zorder=0); x.step(w[m],y[m],where='mid',c='#1F4E79',lw=1.); x.set_xlim(lo,hi); x.set_ylim(-.08,.185); x.tick_params(labelsize=7)
    for l0,nm in L: x.text(l0+(9 if nm.startswith('[N') else 0),top[l0],nm,fontsize=7,ha='center' if not nm.startswith('[N') else 'left',va='bottom')
    x.set_xticks(([3730],[4860,4910,4960,5010],[6550,6600,6650,6700])[k])
    if k: x.set_yticklabels([]); x.spines['left'].set_visible(False); x.tick_params(left=False)
    else: x.set_ylabel('Glow minus surroundings\n(10$^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$ arcsec$^{-2}$)',fontsize=8); panel_letter(x,'a',dx=-.52)
    if k==1: x.set_xlabel('Wavelength in vacuum (Å)')
A=[]
for f in F:
    if f[9] is None: continue
    c=C[f[1]]; dx=(c[0]-f[6])*np.cos(np.radians(c[1])); dy=c[1]-f[7]; A.append((f[0],np.degrees(np.arccos((dx*f[9]+dy*f[10])/np.hypot(dx,dy)/np.hypot(f[9],f[10])))))
x=fig.add_subplot(gs[1]); B=np.arange(0,181,20); n={}
for no,a in sorted(A,key=lambda q:q[1]):
    i=min(int(a//20),8); n[i]=n.get(i,0)+1; x.add_patch(plt.Rectangle((i*20+1,n[i]-1+.06),18,.88,fc='#1F4E79' if i==8 else '#9DB4C9',ec='none')); x.text(i*20+10,n[i]-.5,f'N{no}',fontsize=7,ha='center',va='center',color='w' if i==8 else 'k')
x.axhline(len(A)/9,c='#C1272D',lw=1.,ls=(0,(4,3))); x.text(60,len(A)/9+.12,'chance',fontsize=7,color='#C1272D',va='bottom',ha='center'); x.set_xlim(0,180); x.set_ylim(0,9.2); x.set_xticks([0,60,120,180]); x.set_yticks([0,2,4,6,8]); x.set_xlabel('Angle from the star\'s motion to the glow (degrees)',fontsize=8); x.set_ylabel('Number of glows'); x.text(12,3.6,'ahead of\nthe star',fontsize=7,ha='left',va='bottom'); x.text(156,8.2,'behind the star',fontsize=7,ha='right',va='center'); panel_letter(x,'b',dx=-.2)
fig.savefig('fig4.png',dpi=300); check_figure(fig,'fig4.png',final_width_in=7.2,min_pt=6.9); print(len(A),{k:v for k,v in sorted(n.items())})
