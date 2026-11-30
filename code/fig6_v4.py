src=open(__import__('os').path.expandvars('$NANO_ROOT/code/figs_v4.py')).read().split("# ---------------- Figure 1")[0]; exec(src)
def icon(*a,**k): pass   # author's rule: no icons on data plots, only in the Figure 1 schematic
A=pd.read_csv('data/extraction_A.csv',dtype=str); A=A[~((A.pmid=='36198715')&(A.measure=='other'))&~A.measure.eq('other')|(A.pmid=='31474879')]
nm={'24948901':'Ogneva 2014','25671166':'Pietuch 2015','26346562':'Subbiah 2015','30797235':'Pastrana 2019','30971727':'Rasel 2019','31474879':'Oliveira 2019','34376720':'Ghorbani 2021','36198715':'Meesaragandla 2022','43093728':'Mun 2026'}
ic={'24948901':'fibro','25671166':'epi','26346562':'fibro','30797235':'fibro','31474879':'epi','34376720':'epi','36198715':'mono','43093728':'epi'}
Q=A.groupby(['pmid','direction']).size().unstack(fill_value=0).reindex(columns=['softer','no_change','stiffer'],fill_value=0).reindex(list(nm)); F_=Q.div(Q.sum(1),axis=0)
A['c']=pd.to_numeric(A.control_mean,errors='coerce'); A['t']=pd.to_numeric(A.treated_mean,errors='coerce'); L_=A.dropna(subset=['c','t']).copy(); L_=L_[(L_.c>0)&(L_.t>0)]; L_['lrr']=np.log2(L_.t/L_.c); L_=L_[~((L_.pmid=='30971727')&L_.region.eq('nucleus')&L_.dose_value.astype(str).str.startswith('100'))]
print(Q); print('modulus ratios available:',len(L_),'rows from',L_.pmid.nunique(),'papers; median per paper log2 ratio:\n',L_.groupby('pmid').lrr.agg(['median','min','max','size']).round(2)); L_.to_csv('results4/mech_ratios.csv',index=False)
f=plt.figure(figsize=(183*MM,84*MM)); gs=f.add_gridspec(1,3,width_ratios=[1,1,1.05],wspace=.85,top=.84,left=.17)
a=f.add_subplot(gs[0]); y=np.arange(len(Q))[::-1]; left=np.zeros(len(Q))
for k,c in (('softer',BLUE),('no_change',GREY),('stiffer',TERRA)):
    a.barh(y,F_[k],left=left,color=c,height=.62,label=k.replace('_',' '))
    for yy,l,v,nn in zip(y,left,F_[k],Q[k]):
        if nn: a.text(l+v/2,yy,str(nn),ha='center',va='center',fontsize=7,color=INK if k=='no_change' else 'white')
    left+=F_[k].values
a.set_yticks(y); a.set_yticklabels([nm[p] for p in Q.index],fontsize=7.2); a.set_xlabel('Share of comparisons'); a.set_xticks([0,.5,1]); a.legend(loc='upper center',bbox_to_anchor=(.35,-.17),ncol=3,columnspacing=.8,handlelength=1)
a=f.add_subplot(gs[1]); ps=[p for p in nm if p in set(L_.pmid)]; yy=np.arange(len(ps))[::-1]
for j,p in zip(yy,ps):
    v=L_[L_.pmid==p].lrr; a.scatter(v,j+rng.uniform(-.14,.14,len(v)),s=20,color=[TERRA if x>0 else BLUE for x in v],alpha=.85,lw=0)
    if p in ic: icon(a,ic[p],(-.14,j),2.4 if ic[p]=='epi' else 4.4,('axes fraction','data'))
a.axvline(0,color=INK,lw=.7); a.set_yticks(yy); a.set_yticklabels([nm[p].split()[0] for p in ps],fontsize=7.2); a.set_ylim(-.6,len(ps)-.4); a.set_xticks([-2,-1,0,1,2,3]); a.set_xticklabels(['¼','½','1','2','4','8']); a.set_xlabel('Stiffness, exposed / control'); 
a=f.add_subplot(gs[2]); EN=pd.read_csv('results3/table_corona_enrichment_all.csv'); cl=['Albumin','Apolipoproteins','Complement','Coagulation','Adhesive glycoproteins']; st={'human serum':(SAGE,'o'),'bovine serum':(PLUM,'s'),'mouse lung lavage fluid':(OCHRE,'D')}
for i,k in enumerate(cl):
    for j,(fl,(c,mk)) in enumerate(st.items()): v=EN[EN.fluid==fl][k].replace(0,np.nan).dropna(); a.scatter(v,i+(j-1)*.24+rng.uniform(-.06,.06,len(v)),s=13,color=c,marker=mk,alpha=.85,lw=0)
a.axvline(1,color=INK,lw=.7); a.set_xscale('log'); a.set_yticks(range(5)); a.set_yticklabels(['Albumin','Apolipo-\nproteins','Comple-\nment','Coagu-\nlation','Adhesive'],fontsize=7.2); a.invert_yaxis(); a.set_xlabel('Corona / source fluid, fold'); a.legend(handles=[plt.Line2D([],[],marker=m,ls='',color=c,ms=4,label=l.replace('mouse lung lavage fluid','lung fluid')) for l,(c,m) in st.items()],loc='upper center',bbox_to_anchor=(.36,-.17),ncol=3,handletextpad=0,columnspacing=.5); icon(a,'np',(.93,.93),5.5,'axes fraction')
for a,l,t,dx in zip(f.axes,'abc',('Full texts disagree','Size of the change','Coronas re-weight fluid'),(-.72,-.5,-.42)): panel(a,l,t,dx=dx,dy=1.05)
save(f,'Figure8_mechanics_corona')
