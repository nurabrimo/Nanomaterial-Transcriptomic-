src=open(__import__('os').path.expandvars('$NANO_ROOT/code/figs_v4.py')).read().split("# ---------------- Figure 1")[0]; exec(src)
def icon(*a,**k): pass   # author's rule: no icons on data plots, only in the Figure 1 schematic
D=pd.read_csv('results4/ml_bench.csv'); B=D[(~D.scrambled)&D.tag.isna()]; G=B.groupby(['model','split','controls']).auc.mean(); ms=G.xs(('random','disjoint'),level=(1,2)).sort_values().index.tolist()
f=plt.figure(figsize=(183*MM,132*MM)); gs=f.add_gridspec(2,3,wspace=.75,hspace=.62,width_ratios=[1.15,1,1],left=.07)
a=f.add_subplot(gs[0,0],projection='polar'); th=np.linspace(0,2*np.pi,len(ms),endpoint=False); cl=lambda v:np.r_[v,v[:1]]
for sp,ct,c,ls,lb in (('random','shared',SH,'-','random, shared'),('random','disjoint',DJ,'-','random, separate'),('series','disjoint',NU,'-','unseen, separate')):
    v=np.array([G[(m,sp,ct)] for m in ms]); a.plot(cl(th),cl(v),color=c,lw=1.8,ls=ls,label=lb); a.fill(cl(th),cl(v),color=c,alpha=.07)
a.plot(np.linspace(0,2*np.pi,100),[.5]*100,color=INK,lw=.8,ls=(0,(3,2))); a.set_ylim(.4,.76); a.set_yticks([.5,.6,.7]); a.set_yticklabels(['0.5','0.6','0.7'],fontsize=6.5); a.set_xticks(th); ab={'Gradient boosting':'Boosting','Nearest neighbours':'Neighbors','Neural network':'Neural net','Decision tree':'Tree','Random forest':'Forest','Naive Bayes':'Bayes'}; a.set_xticklabels([ab.get(m,m) for m in ms],fontsize=7); a.tick_params(pad=1); a.grid(color=GREY,lw=.5); a.spines['polar'].set_color(GREY); a.legend(loc='upper center',bbox_to_anchor=(.5,-.13),fontsize=7,labelspacing=.2)
a=f.add_subplot(gs[0,1:]); y=np.arange(len(ms))
for sp,o in (('random',0),('series',0)):
    for ct,c in (('shared',SH),('disjoint',DJ)):
        for i,m in enumerate(ms):
            v=B[(B.model==m)&(B.split==sp)&(B.controls==ct)].groupby('prog').auc.mean(); q=ci(v.values); yy=i+(.14 if ct=='shared' else -.14); a.plot(q,[yy]*2,color=c,lw=1.4,alpha=1 if sp=='random' else .5); a.scatter(v.mean(),yy,s=22,marker='o' if sp=='random' else 'D',facecolor=c if sp=='random' else 'white',edgecolor=c,lw=1,zorder=3)
a.axvline(.5,color=INK,lw=.8,ls=(0,(3,2))); a.set_yticks(y); a.set_yticklabels([m.replace('neighbours','neighbors') for m in ms]); a.set_xlabel('Mean AUC over 24 programs, 95% CI over programs'); a.set_xlim(.42,.79)
a.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=INK,ms=4.5,label='random split'),plt.Line2D([],[],marker='D',ls='',mfc='white',mec=INK,ms=4.5,label='unseen series'),plt.Line2D([],[],color=SH,lw=2,label='shared'),plt.Line2D([],[],color=DJ,lw=2,label='separate')],loc='upper center',bbox_to_anchor=(.45,-.2),ncol=4,columnspacing=1,handletextpad=.3); icon(a,'nn',(.95,.12),7,'axes fraction')
a=f.add_subplot(gs[1,0]); R=B[B.model=='Random forest']; Z=D[D.scrambled]
for i,(sp,l) in enumerate((('random','Random\nsplit'),('series','Unseen\nseries'))):
    for X_,c,o in ((R[(R.split==sp)&(R.controls=='disjoint')],DJ,-.17),(Z[(Z.split==sp)&(Z.controls=='disjoint')],NU,.17)):
        v=X_.groupby('prog').auc.mean(); a.scatter(i+o+rng.uniform(-.06,.06,len(v)),v,s=9,color=c,alpha=.6,lw=0); a.plot([i+o-.12,i+o+.12],[v.mean()]*2,color=INK,lw=1.8)
a.axhline(.5,color=INK,lw=.8,ls=(0,(3,2))); a.set_xticks([0,1]); a.set_xticklabels(['Random\nsplit','Unseen\nseries']); a.set_ylabel('AUC per program'); a.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=DJ,ms=4,label='true labels'),plt.Line2D([],[],marker='o',ls='',color=NU,ms=4,label='shuffled')],loc='upper right',handletextpad=0,bbox_to_anchor=(1.08,1.08))
a=f.add_subplot(gs[1,1]); full=R[R.controls=='disjoint'].groupby('split').auc.mean(); ab_=D[D.tag.notna()].groupby(['tag','split']).auc.mean().unstack(); t=[x for x in ['without material','without dose and time','without cell context','without medium'] if x in ab_.index]
for i,k in enumerate(t[::-1]): a.barh(i+.18,ab_.loc[k,'random']-full['random'],.34,color=DJ); a.barh(i-.18,ab_.loc[k,'series']-full['series'],.34,color='white',edgecolor=DJ,lw=1)
a.axvline(0,color=INK,lw=.7); a.set_yticks(range(len(t))); a.set_yticklabels([x.replace('without ','− ') for x in t[::-1]]); a.set_xlabel('Change in AUC'); a.legend(handles=[plt.Rectangle((0,0),1,1,fc=DJ,label='random'),plt.Rectangle((0,0),1,1,fc='white',ec=DJ,label='unseen')],loc='upper center',bbox_to_anchor=(.3,-.25),ncol=2,handlelength=1)
a=f.add_subplot(gs[1,2]); I=pd.read_csv('results4/shap_split_half.csv'); ft=[c for c in I.columns if c not in('b','h')]; tp=I[ft].mean().sort_values(ascending=False).index[:9]; lab={'t':'time','prot':'medium protein','coat':'coating','mat_class_Ag':'silver','mat_class_SiO2':'silica','geometry_fibre':'fiber shape','lineage_epithelial':'epithelial','lineage_myeloid':'myeloid'}
for i,k in enumerate(tp[::-1]):
    v=I[k]*100; a.plot([v.min(),v.max()],[i,i],color=GREY,lw=3,solid_capstyle='round'); a.scatter(v,[i]*len(v),s=9,color=PLUM,alpha=.7,lw=0,zorder=3)
rr=np.mean([ss.spearmanr(I[(I.b==b)&(I.h==0)][ft].values[0],I[(I.b==b)&(I.h==1)][ft].values[0])[0] for b in I.b.unique()]); a.set_yticks(range(len(tp))); a.set_yticklabels([lab.get(k,k) for k in tp[::-1]],fontsize=7); a.set_xlabel('Share of |SHAP| [%]'); a.set_xlim(left=0); a.text(.5,-.36,'rank ρ = %.2f between study halves'%rr,transform=a.transAxes,ha='center',fontsize=7)
ax=f.axes
for a,l,t,dx,dy in ((ax[0],'a','Eight algorithms',-.12,1.16),(ax[1],'b','Every model loses accuracy',-.28,1.03),(ax[2],'c','Shuffled labels',-.26,1.1),(ax[3],'d','Feature removal',-.6,1.1),(ax[4],'e','Unstable explanations',-.5,1.1)): panel(a,l,t,dx=dx,dy=dy)
save(f,'Figure7_ml')
# ToC graphic: see fig_toc_v5.py
