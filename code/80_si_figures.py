"""Supporting figures S1-S9 and the sensitivity table, all from saved results."""
import io, contextlib
src=open(__import__('os').path.expandvars('$NANO_ROOT/code/figs_v4.py')).read().split("# ---------------- Figure 1")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
import matplotlib as mpl
plt.rcParams.update({'font.size':7.5,'axes.labelsize':7.5,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'axes.titlesize':8})
RD,BU,GY='#cf4f3b','#2f6690','#8b8f94'
def sv(f,n): f.savefig(f'figures_si/{n}.png',dpi=400,facecolor='white',bbox_inches='tight',pad_inches=.03); f.savefig(f'figures_si/{n}_prev.png',dpi=110,facecolor='white',bbox_inches='tight',pad_inches=.03); plt.close(f)
nf=lambda x,d=2:(lambda t:(t[1:] if float(t)==0 and t[0]=='-' else t).replace('-','−'))(f'{x:.{d}f}')
def lab(a,s,dx=-.12,dy=1.04): a.text(dx,dy,s,transform=a.transAxes,fontsize=10,fontweight='bold',va='bottom')
def clean(a): [a.spines[k].set_visible(False) for k in('top','right')]
P=pd.read_csv('results4/corpus/corpus_pairs.csv'); P['h']=P.nc//2; P['fs']=P.nt/(P.nt+P.h); P['ff']=P.nt/(P.nt+P.nc); g=np.random.default_rng(0)
ci=lambda v:np.percentile([g.choice(v,len(v)).mean() for _ in range(5000)],[2.5,97.5])
# mixed-condition pairs found by a text check of the stored (truncated) group labels
import re
tm=lambda s:tuple(re.findall(r'(\d+(?:\.\d+)?)\s*(?:h|hr|hrs|hour|hours|d|day|days)\b',s)); P['ta'],P['tb']=P.a.map(tm),P.b.map(tm)
mix=(P.ta!=P.tb)&(P.ta.map(len)>0)&(P.tb.map(len)>0); P[mix][['gse','a','b','g_full','g_same','g_disj']].to_csv('acs/mixed_pairs.csv',index=False)
rows=[]
for l,q in [('All pairs',P),('One control per half',P[P.h==1]),('Two controls per half',P[P.h==2]),('Three or more controls per half',P[P.h>=3]),('At least four controls',P[P.nc>=4]),('At least six controls',P[P.nc>=6]),('Without pairs of mixed conditions',P[~mix]),('RNA sequencing',P[P.kind=='RNA-seq']),('Arrays',P[P.kind=='array']),('Series with at least three pairs',P[P.groupby('gse').gse.transform('size')>=3])]:
    m=q.groupby('gse')[['g_full','g_same','g_disj','ff','fs']].mean(); r=dict(subset=l,series=len(m),pairs=len(q))
    for k in('g_full','g_same','g_disj'): r[k]=m[k].mean(); r[k+'_lo'],r[k+'_hi']=ci(m[k].values)
    r.update(exp_full=m.ff.mean(),exp_half=m.fs.mean(),lower=int((m.g_disj<m.g_same).sum()),lower_full=int((m.g_disj<m.g_full).sum())); rows.append(r)
R=pd.DataFrame(rows); R.to_csv('acs/sensitivity.csv',index=False); print(R.round(2).to_string())
# S1
s=pd.read_csv('results4/corpus/corpus_status.csv').iloc[:,1].str.replace(r'\d+ pairs','pairs',regex=True).value_counts()
fl=[('Found by search',869),('Sample tables retrieved',798),('Labeled by rules',161),('Labels kept',int(s.sum())),('Usable matrix',int(s['ok, pairs']+s['matrix ok, <2 nano groups per control'])),('Analyzed (≥1 pair)',int(s['ok, pairs']))]; print(fl)
f,A=plt.subplots(1,2,figsize=(165*MM,58*MM),gridspec_kw=dict(wspace=.42,width_ratios=[1,1])); a=A[0]; y=range(len(fl))[::-1]; a.barh(list(y),[v for _,v in fl],color=[GY,GY,GY,BU,BU,RD],height=.66); a.set_yticks(list(y)); a.set_yticklabels([k for k,_ in fl]); [a.text(v+12,i,str(v),va='center',fontsize=7) for i,(_,v) in zip(y,fl)]; a.set_xlim(0,1000); a.set_xlabel('GEO series [number]'); clean(a); lab(a,'a',-.62)
a=A[1]; v=P.nc.value_counts().sort_index(); a.bar([str(k) for k in v.index],v.values,color=[RD if k<4 else BU for k in v.index],width=.7); [a.text(i,q+6,str(q),ha='center',fontsize=7) for i,q in enumerate(v.values)]; a.set_ylim(0,425); a.set_xlabel('Controls available to the pair [number]'); a.set_ylabel('Pairs [number]'); clean(a); lab(a,'b',-.22); a.legend(handles=[plt.Rectangle((0,0),1,1,color=RD,label='one control per half'),plt.Rectangle((0,0),1,1,color=BU,label='two or more per half')],frameon=False,loc='upper right'); sv(f,'S1')
# S2
m=P.groupby('gse').agg(full=('g_full','mean'),same=('g_same','mean'),disj=('g_disj','mean'),n=('gse','size'),kind=('kind','first')).sort_values('same'); f,A=plt.subplots(1,2,figsize=(165*MM,118*MM),gridspec_kw=dict(wspace=.5),sharex=True); k=(len(m)+1)//2
for a,q in zip(A,(m.iloc[-k:],m.iloc[:-k])):
    y=np.arange(len(q)); a.hlines(y,q.disj,q.same,color='#d3d3d3',lw=1.6,zorder=1); a.axvline(0,color='#555555',lw=.6); a.scatter(q.full,y,s=13,marker='|',color='#333333',lw=1.1,zorder=3); a.scatter(q.same,y,s=13,color=RD,zorder=2,lw=0); a.scatter(q.disj,y,s=13,color=BU,zorder=2,lw=0); a.set_yticks(y); a.set_yticklabels([f'{i} ({n})' for i,n in zip(q.index,q.n)]); a.set_ylim(-.7,k-.3); a.set_xlabel('Gene-level similarity, $r$'); a.set_xlim(-.5,1); clean(a)
f.legend(handles=[plt.Line2D([],[],marker='o',ls='',ms=4,color=RD,label='shared half'),plt.Line2D([],[],marker='o',ls='',ms=4,color=BU,label='separate halves'),plt.Line2D([],[],marker='|',ls='',ms=6,mew=1.2,color='#333333',label='all controls, shared')],ncol=3,frameon=False,loc='upper center',bbox_to_anchor=(.5,.935)); sv(f,'S2')
# S3
f,a=plt.subplots(figsize=(150*MM,80*MM)); y=np.arange(len(R))[::-1]*1.0
for key,c,o in(('g_full','#333333',.22),('g_same',RD,0),('g_disj',BU,-.22)): a.errorbar(R[key],y+o,xerr=[R[key]-R[key+'_lo'],R[key+'_hi']-R[key]],fmt='o',ms=3.6,color=c,elinewidth=1,lw=0)
a.scatter(R.exp_half,y,marker='x',s=16,color=RD,lw=1,zorder=4); a.set_yticks(y); a.set_yticklabels([f'{r.subset}\n({r.series} series, {r.pairs} pairs)' for r in R.itertuples()]); a.axvline(0,color='#555555',lw=.6); a.set_xlim(-.05,.9); a.set_xlabel('Mean gene-level similarity, $r$ (95% confidence interval)'); clean(a)
f.legend(handles=[plt.Line2D([],[],marker='o',ls='',ms=4,color='#333333',label='all controls, shared'),plt.Line2D([],[],marker='o',ls='',ms=4,color=RD,label='shared half'),plt.Line2D([],[],marker='o',ls='',ms=4,color=BU,label='separate halves'),plt.Line2D([],[],marker='x',ls='',ms=4,color=RD,label='noise alone, shared half')],ncol=4,frameon=False,loc='upper center',bbox_to_anchor=(.42,.97),columnspacing=1,handletextpad=.2); sv(f,'S3')
# S4
Tn=pd.read_csv('results4/corpus/theory_null.csv').groupby(['nt','nc']).agg(obs=('obs','mean'),theory=('theory','first'),n=('gse','nunique')).reset_index(); f,A=plt.subplots(1,3,figsize=(200*MM,56*MM),gridspec_kw=dict(wspace=.2))
for a,(k,t,cm,lo,hi),l in zip(A,[('obs','Observed','YlOrRd',0,.85),('theory','Equation (1)','YlOrRd',0,.85),('d','Observed − expected','RdBu_r',-.12,.12)],'abc'):
    q=Tn.assign(d=Tn.obs-Tn.theory).pivot(index='nt',columns='nc',values=k); nn=Tn.pivot(index='nt',columns='nc',values='n'); im=a.imshow(q,cmap=cm,vmin=lo,vmax=hi,aspect='auto')
    for i in range(q.shape[0]):
        for j in range(q.shape[1]):
            if not np.isnan(q.iloc[i,j]): x=q.iloc[i,j]; dark=(x-lo)/(hi-lo); a.text(j,i,nf(x),ha='center',va='center',fontsize=6.1,color='white' if (dark>.72 or (k=='d' and dark<.15)) else '#222222')
    a.set_xticks(range(q.shape[1])); a.set_xticklabels(q.columns); a.set_yticks(range(q.shape[0])); a.set_yticklabels(q.index); a.set_xlabel('Controls, $n_c$'); a.set_title(t); lab(a,l,-.1,1.02)
A[0].set_ylabel('Exposed replicates, $n_t$'); sv(f,'S4'); print('series per cell',Tn.n.min(),Tn.n.max()); Tn.to_csv('acs/size_law.csv',index=False)
# S5, S6
D=pd.read_csv('results4/ml_bench.csv'); Q=D[(~D.scrambled)&D.tag.isna()].copy(); Q['des']=Q.split+'|'+Q.controls; od=['random|shared','random|disjoint','series|shared','series|disjoint']; dl=['Random,\nshared','Random,\nseparate','Unseen,\nshared','Unseen,\nseparate']
f,A=plt.subplots(1,4,figsize=(172*MM,74*MM),sharey=True,gridspec_kw=dict(wspace=.12))
for a,(k,t,lo,hi,c0),l in zip(A,[('auc','AUC',.3,.7,.5),('bacc','Balanced accuracy',.3,.7,.5),('mcc','Matthews correlation',-.35,.35,0),('ap','Precision gain',-.25,.25,0)],'abcd'):
    q=Q.pivot_table(index='model',columns='des',values=k)[od]; a.imshow(q,cmap='RdBu_r',vmin=lo,vmax=hi,aspect='auto'); [a.text(j,i,nf(q.iloc[i,j]),ha='center',va='center',fontsize=6.5,color='white' if abs(q.iloc[i,j]-c0)>.75*(hi-c0) else '#222222') for i in range(8) for j in range(4)]; a.set_xticks(range(4)); a.set_xticklabels([x.replace('\n',' ') for x in dl],rotation=50,ha='right',rotation_mode='anchor'); a.set_yticks(range(8)); a.set_yticklabels([x.replace('neighbours','neighbors') for x in q.index]); a.set_title(t); lab(a,l,-.06,1.06)
sv(f,'S5'); Q.pivot_table(index='model',columns='des',values='auc')[od].to_csv('acs/auc_model.csv')
q=Q.pivot_table(index='prog',columns='des',values='auc')[od]; q=q.loc[q['random|shared'].sort_values(ascending=False).index]; f,a=plt.subplots(figsize=(112*MM,118*MM)); im=a.imshow(q,cmap='RdBu_r',vmin=.2,vmax=.8,aspect='auto'); [a.text(j,i,'%.2f'%q.iloc[i,j],ha='center',va='center',fontsize=6.5,color='white' if abs(q.iloc[i,j]-.5)>.23 else '#222222') for i in range(len(q)) for j in range(4)]
nm=lambda s:s.replace('HALLMARK_','').replace('_',' ').capitalize().replace('Tnfa signaling via nfkb','TNFα signaling via NF-κB').replace('Il6 jak stat3','IL6–JAK–STAT3').replace('Il2 stat5','IL2–STAT5').replace('Mtorc1','mTORC1').replace('Myc','MYC').replace('E2f','E2F').replace('G2m','G2M').replace('Kras','KRAS').replace('Uv ','UV ').replace('Pi3k akt mtor','PI3K–AKT–mTOR').replace('Dna ','DNA ').replace('Tgf beta','TGFβ').replace(' dn',' down')
a.set_yticks(range(len(q))); a.set_yticklabels([nm(x) for x in q.index]); a.set_xticks(range(4)); a.set_xticklabels(dl); f.colorbar(im,ax=a,shrink=.5,label='AUC'); sv(f,'S6'); print(list(map(nm,q.index)))
# S7
I=pd.read_csv('results4/shap_split_half.csv'); F=[c for c in I if c not in('b','h')]; t=I[F].mean().sort_values(ascending=False).index[:15]; M_=I.sort_values(['b','h'])[t].T; f,A=plt.subplots(1,2,figsize=(170*MM,76*MM),gridspec_kw=dict(width_ratios=[2.1,1],wspace=.32)); a=A[0]; im=a.imshow(M_,cmap='YlOrBr',vmin=0,aspect='auto'); a.set_xticks(range(12)); a.set_xticklabels([f'{b+1}{"AB"[h]}' for b in range(6) for h in range(2)]); [a.axvline(x+.5,color='white',lw=1.6) for x in range(1,11,2)]
fn={'t':'Exposure time','dose':'Dose rank','size':'Particle size','coat':'Coating','prot':'Protein in medium'}; a.set_yticks(range(15)); a.set_yticklabels([fn.get(x,x.replace('lineage_','Lineage: ').replace('mat_class_','Material: ').replace('geometry_fibre','Geometry: fiber').replace('geometry_','Geometry: ').replace('organism_','Organism: ').replace('technology_','Technology: ')) for x in t]); a.set_xlabel('Division of the series (1–6) and half (A, B)'); f.colorbar(im,ax=a,label='Share of absolute SHAP',shrink=.8); lab(a,'a',-.5)
rr=[I[(I.b==b)&(I.h==0)][F].iloc[0].corr(I[(I.b==b)&(I.h==1)][F].iloc[0],method='spearman') for b in range(6)]; a=A[1]; a.bar(range(1,7),rr,color=BU,width=.65); a.axhline(np.mean(rr),color=RD,lw=1,ls=(0,(3,2))); a.set_ylim(0,1); a.set_xticks(range(1,7)); a.set_xlabel('Division of the series'); a.set_ylabel('Rank correlation between halves, $ρ$'); clean(a); lab(a,'b',-.3); sv(f,'S7'); print('shap rho',np.round(rr,2),np.mean(rr))
# S8
K=pd.read_csv('results4/particle_ion_by_dose.csv'); tt=sorted(K.time.unique()); f,A=plt.subplots(len(tt),3,figsize=(140*MM,42*len(tt)*MM),gridspec_kw=dict(wspace=.12,hspace=.28),squeeze=False)
for i,t_ in enumerate(tt):
    for j,l_ in enumerate(['low','mid','high']):
        a=A[i][j]; q=K[(K.time==t_)&(K.lev==l_)].pivot(index='metal',columns='ion',values='r').reindex(index=['Zn','Ni','Al'],columns=['Zn','Ni','Al']); im=a.imshow(q,cmap='RdBu_r',vmin=-1,vmax=1); [a.text(y_,x_,'–' if np.isnan(q.iloc[x_,y_]) else nf(q.iloc[x_,y_]),ha='center',va='center',fontsize=7,color='white' if abs(q.iloc[x_,y_])>.7 else '#222222') for x_ in range(3) for y_ in range(3)]
        a.set_xticks(range(3)); a.set_yticks(range(3)); a.set_xticklabels(['Zn','Ni','Al'] if i==len(tt)-1 else []); a.set_yticklabels(['Zn','Ni','Al'] if j==0 else [])
        if i==0: a.set_title({'low':'Lowest dose','mid':'Intermediate doses','high':'Highest dose'}[l_])
        if j==0: a.set_ylabel(f'{t_:g} h\nParticle metal')
        if i==len(tt)-1: a.set_xlabel('Salt metal')
f.colorbar(im,ax=A,shrink=.6,label='Gene-level similarity, $r$'); sv(f,'S8'); print('ion cells',len(K),K.groupby(['time','lev']).size().to_dict())
# S9
E=pd.read_csv('results3/table_corona_enrichment_all.csv').sort_values(['study','condition']); cl=['Albumin','Apolipoproteins','Complement','Coagulation','Adhesive glycoproteins']; q=np.log2(E[cl].replace(0,np.nan)); f,a=plt.subplots(figsize=(125*MM,112*MM)); cm=mpl.colormaps['RdBu_r'].copy(); cm.set_bad('#dddddd'); im=a.imshow(q,cmap=cm,vmin=-5,vmax=5,aspect='auto'); [a.text(j,i,'' if np.isnan(q.iloc[i,j]) else nf(q.iloc[i,j],1),ha='center',va='center',fontsize=6.5,color='white' if abs(q.iloc[i,j])>3.6 else '#222222') for i in range(len(q)) for j in range(5)]
a.set_xticks(range(5)); a.set_xticklabels(['Albumin','Apolipo-\nproteins','Comple-\nment','Coagu-\nlation','Adhesive\nglycoproteins']); a.set_yticks(range(len(E))); a.set_yticklabels([f'{r.condition} ({r.study})' for r in E.itertuples()]); b=np.where(E.study.values[1:]!=E.study.values[:-1])[0]; [a.axhline(x+.5,color='#222222',lw=1.2) for x in b]; f.colorbar(im,ax=a,shrink=.5,label='log$_2$ (corona share / source-fluid share)'); sv(f,'S9')
print('mixed',P[mix].gse.value_counts().to_dict())
