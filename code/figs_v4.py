import os, sys, re, itertools, numpy as np, pandas as pd, scipy.stats as ss, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
from PIL import Image
sys.path.insert(0,os.path.expandvars('$NANO_ROOT/code')); from figstyle import *
setup(); W=os.path.expandvars('$NANO_ROOT'); os.chdir(W); os.makedirs('figures4',exist_ok=True); rng=np.random.default_rng(4)
SH,DJ,NU=TERRA,BLUE,MID       # shared controls, disjoint controls, null: same colours in every figure
def save(f,n): [f.savefig(f'figures4/{n}.{e}',dpi=d,facecolor='white',bbox_inches='tight') for e,d in (('png',600),('pdf',None))]; f.savefig(f'figures4/{n}_preview.png',dpi=105,facecolor='white',bbox_inches='tight'); plt.close(f)
_c={}
def icon(ax,n,xy,mm,coords='data',z=6):   # mm = icon height on the page
    if n not in _c:
        im=Image.open(f'icons/png/{n}.png').convert('RGBA').convert('RGBa'); im=im.resize([max(1,int(v*440/max(im.size))) for v in im.size],Image.LANCZOS).convert('RGBA'); q=np.asarray(im).copy(); q[q[...,3]<8]=(255,255,255,0); _c[n]=q
    im=_c[n]; ab=AnnotationBbox(OffsetImage(im,zoom=mm*72/25.4/im.shape[0],interpolation='bilinear',resample=True),xy,xycoords=coords,frameon=False,pad=0,box_alignment=(.5,.5),zorder=z,annotation_clip=False); ax.add_artist(ab)
P=pd.read_csv('results4/corpus/corpus_pairs.csv'); N=pd.read_csv('results4/corpus/corpus_null.csv'); TH=pd.read_csv('results4/corpus/theory_null.csv')
M=P.groupby('gse').agg(g_same=('g_same','mean'),g_disj=('g_disj','mean'),kind=('kind','first'),new=('new','first'),n=('g_same','size'))
ci=lambda v:np.percentile([rng.choice(v,len(v)).mean() for _ in range(4000)],[2.5,97.5])
# ---------------- Figure 1: see fig1_v5.py. The two draws below keep the random-number sequence of the published figures.
for r in (.5,0): rng.multivariate_normal([0,0],[[1,r],[r,1]],500)
def icon(*a,**k): pass   # author's rule: no icons on data plots, only in the Figure 1 schematic
# ---------------- Figure 2: law
f,ax=plt.subplots(1,3,figsize=(183*MM,64*MM),gridspec_kw=dict(wspace=.5)); f.subplots_adjust(top=.8)
a=ax[0]; Q=TH.groupby(['nt','nc']).agg(o=('obs','mean'),s=('obs','sem'),t=('theory','first'),k=('gse','nunique')).reset_index(); a.plot([0,.85],[0,.85],color=GREY,lw=1.2)
a.errorbar(Q.t,Q.o,yerr=1.96*Q.s,fmt='none',ecolor=MID,lw=.6); a.scatter(Q.t,Q.o,s=6+3*Q.k,c=[[SAGE,OCHRE,SH,PLUM][n-1] for n in Q.nt],zorder=3,lw=0); a.set_xlabel('Predicted, $n_t/(n_t+n_c)$'); a.set_ylabel('Observed with no exposure, $r$'); a.text(.04,.96,'$r$ = %.3f'%np.corrcoef(Q.o,Q.t)[0,1],transform=a.transAxes,va='top'); icon(a,'dish_blue',(.83,.17),7,'axes fraction')
a.legend(handles=[plt.Line2D([],[],marker='o',ls='',ms=4,color=c,label=str(i+1)) for i,c in enumerate([SAGE,OCHRE,SH,PLUM])],title='treated ($n_t$)',title_fontsize=7,loc='upper left',bbox_to_anchor=(0,.88),handletextpad=.1,labelspacing=.2)
a=ax[1]; n=N.groupby('gse')[['g_same','g_disj']].mean()
for i,(c,col) in enumerate((('g_same',SH),('g_disj',DJ))): a.scatter(i+rng.uniform(-.17,.17,len(n)),n[c],s=14,color=col,alpha=.75,lw=0); a.plot([i-.3,i+.3],[n[c].mean()]*2,color=INK,lw=1.8)
for y in (.5,0): a.axhline(y,color=MID,lw=.8,ls=(0,(3,2)),zorder=0)
a.text(1.62,.5,'theory',fontsize=7,color=MID,va='bottom',ha='right'); a.set_xticks([0,1]); a.set_xticklabels(['Shared\ncontrols','Separate\ncontrols']); a.set_xlim(-.6,1.65); a.set_ylabel('Pseudo-exposure similarity, $r$')
a=ax[2]; x=np.linspace(1,30,200)
for nt,c in ((2,OCHRE),(3,SH),(6,PLUM)): a.plot(x,nt/(nt+x),color=c,lw=1.8); a.plot([],[],color=c,lw=1.8,label='$n_t$ = %d'%nt)
a.scatter([3],[.5],s=34,color=SH,zorder=4); a.annotate('3 vs 3',(3,.5),(8.5,.5),fontsize=7.5,arrowprops=dict(arrowstyle='-',lw=.6)); a.set_xlabel('Shared control replicates, $n_c$'); a.set_ylabel('Similarity expected from noise, $r$'); a.set_xlim(1,30); a.set_ylim(0,.9); a.legend(loc='upper right',handlelength=1.2)
for a,l,t in zip(ax,'abc',('The law holds in real data','No exposure, yet r ≈ 0.5','More controls, less artifact')): panel(a,l,t,dx=-.2,dy=1.07)
save(f,'Figure2_law')
# ---------------- Figure 3: corpus
f=plt.figure(figsize=(183*MM,96*MM)); gs=f.add_gridspec(1,3,width_ratios=[1.75,.85,1],wspace=.55,top=.86)
a=f.add_subplot(gs[0]); m=M.sort_values('g_same'); y=np.arange(len(m)); a.hlines(y,m.g_disj,m.g_same,color=GREY,lw=1.4); a.scatter(m.g_same,y,s=15,color=SH,zorder=3,lw=0,label='shared'); a.scatter(m.g_disj,y,s=15,color=DJ,zorder=3,lw=0,label='separate'); a.scatter([-.56]*int(m.new.sum()),y[m.new.values],marker='s',s=7,color=OCHRE,lw=0,label='new series'); a.axvline(0,color=INK,lw=.6); a.set_yticks([]); a.set_ylabel('%d series'%len(m)); a.set_xlabel('Similarity of two nanomaterial effects, $r$'); a.set_xlim(-.61,1); a.set_ylim(-1,len(m)); a.set_xticks([-.5,0,.5,1]); a.legend(loc='upper center',bbox_to_anchor=(.5,-.13),ncol=3,handletextpad=.1,columnspacing=1)
a=f.add_subplot(gs[1]); g=[('New',M[M.new]),('Curated',M[~M.new]),('RNA-seq',M[M.kind=='RNA-seq']),('Array',M[M.kind=='array'])]
for i,(l,d) in enumerate(g):
    for c,col,o in (('g_same',SH,.12),('g_disj',DJ,-.12)): q=ci(d[c].values); a.plot(q,[i+o]*2,color=col,lw=1.6); a.scatter(d[c].mean(),i+o,color=col,s=26,zorder=3,lw=0)
a.set_yticks(range(4)); a.set_yticklabels(['%s\n(%d)'%(l,len(d)) for l,d in g]); a.invert_yaxis(); a.set_ylim(3.95,-.6); a.axvline(0,color=INK,lw=.6); a.set_xlabel('Mean $r$, 95% CI'); a.set_xlim(-.05,.8)
a=f.add_subplot(gs[2]); L_=[('No exposure',n.g_same.mean(),n.g_disj.mean()),('Nano-\nmaterials',M.g_same.mean(),M.g_disj.mean())]
for i,(l,s,d) in enumerate(L_): a.bar(i-.18,s,.34,color=SH); a.bar(i+.18,d,.34,color=DJ); a.text(i-.18,s+.015,'%.2f'%s,ha='center',fontsize=7.5); a.text(i+.18,max(d,0)+.015,'%.2f'%d,ha='center',fontsize=7.5)
a.set_xticks([0,1]); a.set_xticklabels([q[0] for q in L_]); a.set_ylabel('Mean similarity, $r$'); a.set_ylim(0,.72); icon(a,'dish_blue',(0,.74),7); icon(a,'np',(1,.75),7)
for a,l,t in zip(f.axes,'abc',('Every series falls','Holds in each subset','Against the noise floor')): panel(a,l,t,dx=-.1 if l=='a' else -.36,dy=1.03)
save(f,'Figure3_corpus')
# ---------------- Figure 4: what fails and what survives
K=pd.read_csv('results4/particle_ion_by_dose.csv')  # saved result; computed from GSE246159 (see 40_module_figure_test.py)
f=plt.figure(figsize=(183*MM,78*MM)); gs=f.add_gridspec(1,3,width_ratios=[1.15,.95,1.25],wspace=.62,top=.83)
a=f.add_subplot(gs[0]); S=pd.read_csv('results4/split_control_pairs.csv').groupby('ds')[['same_half','disjoint']].mean().sort_values('same_half'); y=np.arange(len(S)); a.hlines(y,S.disjoint,S.same_half,color=GREY,lw=1.6); a.scatter(S.same_half,y,color=SH,s=24,zorder=3,lw=0); a.scatter(S.disjoint,y,color=DJ,s=24,zorder=3,lw=0); a.axvline(0,color=INK,lw=.6); a.set_yticks(y); a.set_yticklabels([s.replace('EMTAB6396_','E-MTAB-6396 ') for s in S.index],fontsize=6.8); a.set_xlabel('Two material classes, ρ')
a=f.add_subplot(gs[1]); I=pd.read_csv('results4/ion_split_control.csv').groupby('ds')[['shared','disjoint']].mean()
for _,q in I.iterrows(): a.plot([0,1],q.values,color=GREY,lw=1.2)
a.scatter([0]*len(I),I.shared,color=SH,s=24,zorder=3,lw=0); a.scatter([1]*len(I),I.disjoint,color=DJ,s=24,zorder=3,lw=0); a.axhline(0,color=INK,lw=.6); a.set_xticks([0,1]); a.set_xticklabels(['Shared\ncontrols','Separate\ncontrols']); a.set_xlim(-.4,1.4); a.set_ylim(-.45,1.0); a.set_yticks([0,.5,1]); a.set_ylabel('Particle versus its ion, ρ'); icon(a,'np_silver',(.5,1.14),6)
a=f.add_subplot(gs[2]); lv=['low','mid','high']
for own,c,l in ((True,SAGE,'own ion'),(False,NU,'other metal’s ion')):
    q=K[(K.own==own)&(K.time>2)]; mm=q.groupby('lev').r.mean()[lv]; a.plot(range(3),mm,color=c,lw=2,label=l,zorder=2)
    for i,v in enumerate(lv): w=q[q.lev==v].r; a.scatter(i+rng.uniform(-.1,.1,len(w)),w,s=14,color=c,alpha=.8,lw=0,zorder=3)
a.axhline(0,color=INK,lw=.6); a.set_xticks(range(3)); a.set_xticklabels(['Low','Middle','High']); a.set_xlabel('Dose level (24 and 48 h)'); a.set_ylabel('Particle versus ion, $r$'); a.set_ylim(-.25,1.0); a.legend(loc='upper left',handlelength=1.2); icon(a,'np',(.14,.6),6,'axes fraction'); icon(a,'dish',(.34,.6),6,'axes fraction')
for a,l,t,dx in zip(f.axes,'abc',('Material claim not supported','Ion claim weakens','Signal survives at high dose'),(-.62,-.3,-.22)): panel(a,l,t,dx=dx,dy=1.06)
save(f,'Figure5_claims'); print('figures 1-4 done')
