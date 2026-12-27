"""Figure 3: brightness in the picture against brightness in the spectra, and how sure each is."""
import csv,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; exec(open('helpers.py').read()); apply_figure_style(sizes=(9,8,7))
R=list(csv.DictReader(open('data/matches.csv'))); f=lambda r,k:float(r[k]); Z=np.array(open('data/random_5007.txt').read().split('\n')[1].split(),int)
S=dict(find=('o','#1F4E79','our finds N1 to N15'),weak=('o','#1F4E79','N16 and N19'),known=('s','#D98200','known nebulas'),false=('X','#6B6B6B','false glows'))
fig,(a,b)=plt.subplots(1,2,figsize=(6.8,3.3),gridspec_kw=dict(width_ratios=(1,1.18),wspace=.42,left=.075,right=.985,top=.90,bottom=.135))
a.plot([0,1.6],[0,1.6],c='.7',lw=.9,ls=(0,(4,3)),zorder=0); a.text(1.47,1.60,'equal',fontsize=7,color='#6B6B6B',ha='center',va='bottom',rotation=0); a.axhline(0,c='.8',lw=.8,zorder=0)
for g,(m,c,l) in S.items():
    q=[r for r in R if r['group']==g]; a.errorbar([f(r,'picture_R') for r in q],[f(r,'h5007_R') for r in q],yerr=[1.17*f(r,'e5007_R') for r in q],fmt=m,c=c,mfc=c if g!='weak' else 'w',ms=4.8,lw=.9,label=l,zorder=3)
a.set_xlim(0,1.62); a.set_ylim(-.6,2.2); a.set_xlabel('Peak of the glow in the picture (rayleighs)'); a.set_ylabel('Height of the same shape in the spectra\n(5007 Å line, rayleighs)'); panel_letter(a,'a',dx=-.17)
a.legend(loc='upper left',fontsize=7,handletextpad=.3,borderaxespad=.1,labelspacing=.25)
rows=(('find','Our finds\nN1 to N15'),('known','Known\nnebulas'),('false','False\nglows')); b.axvline(0,c='.8',lw=.8,zorder=0); b.axvspan(-3,3,color='#F0F0F0',zorder=-1)
for i,(g,l) in enumerate(rows):
    q=sorted(f(r,'h5007_R')/f(r,'e5007_R') for r in R if r['group']==g); y=3-i; n=len(q); b.plot(q,[y+.13*((k%3)-1) for k in range(n)],S[g][0],c=S[g][1],ms=4.6)
x=np.arange(-5,5,.5); x,Z=x[Z>0],Z[Z>0]; b.bar(x+.25,Z/Z.max()*.75,width=.5,bottom=-.38,color='.6'); b.text(5.0,-.05,'587 tests at 99 random places,\nthe highest at 3.0',fontsize=7,va='center')
b.set_yticks([3,2,1,0]); b.set_yticklabels([l for g,l in rows]+['Random\nplaces'],fontsize=8); b.set_ylim(-.5,3.5); b.set_xlim(-4,17); b.set_xlabel('Height divided by its error'); b.tick_params(axis='y',length=0); panel_letter(b,'b',dx=-.2)
fig.savefig('fig3.png',dpi=300); check_figure(fig,'fig3.png',final_width_in=7.2,min_pt=6.9)
