src=open(__import__('os').path.expandvars('$NANO_ROOT/code/figs_v4.py')).read().split("# ---------------- Figure 1")[0]; exec(src)
def icon(*a,**k): pass
from scipy.cluster.hierarchy import linkage, leaves_list
from matplotlib.colors import ListedColormap
z=np.load('results4/ml_targets.npz'); X,YA,YB,ser,feat,prog=z['X'],z['YA'],z['YB'],z['series'],list(z['feat']),list(z['prog'])
def rk(M): M=pd.DataFrame(M); M=M.fillna(M.median()); R=M.rank(axis=1).values; R=R-R.mean(1,keepdims=True); return R/np.linalg.norm(R,axis=1,keepdims=True)
nr=YA.shape[1]; S=np.mean([rk(YA[:,r])@rk(YA[:,r]).T for r in range(nr)],0); Dj=np.mean([(rk(YA[:,r])@rk(YB[:,r]).T+rk(YB[:,r])@rk(YA[:,r]).T)/2 for r in range(nr)],0)
pick=lambda pre:np.array([next((f[len(pre):] for j,f in enumerate(feat) if f.startswith(pre) and X[i,j]>0),'other') for i in range(len(X))]); lin,mat=pick('lineage_'),pick('mat_class_')
size=pd.Series(ser).value_counts(); order=np.concatenate([ (lambda ix: ix[leaves_list(linkage(rk(YA.mean(1))[ix],'average'))] if len(ix)>2 else ix)(np.where(ser==g)[0]) for g in size.index]); n=len(order); same=ser[:,None]==ser[None,:]; off=~np.eye(n,dtype=bool)
print('exposures',n,'| within-series mean rho: shared %.2f, separate %.2f | between-series: %.3f, %.3f'%(S[same&off].mean(),Dj[same&off].mean(),S[~same].mean(),Dj[~same].mean()))
LC={'epithelial':TERRA,'myeloid':BLUE,'mesenchymal/stem':SAGE,'lymphoid/blood':OCHRE,'endothelial':PLUM,'neural':MID}
top=['carbon nanotubes','Ag','SiO2','TiO2','ZnO','Au','CeO2']; MC=dict(zip(top,[INK,'#9aa5b1',OCHRE,BLUE,SAGE,'#e7c65b',PLUM])); rgb=mpl.colors.to_rgb
def strip(ax,vals,cm,vert): im=np.array([rgb(cm.get(v,GREY)) for v in vals]); ax.imshow(im[:,None] if vert else im[None],aspect='auto',interpolation='nearest'); ax.axis('off')
# ---- Figure: 255 x 255 map
f=plt.figure(figsize=(183*MM,176*MM)); a=f.add_axes([.07,.1,.78,.811]); C=np.where(np.triu(np.ones((n,n)),1)>0,S[np.ix_(order,order)],Dj[np.ix_(order,order)]); np.fill_diagonal(C,np.nan); cm=mpl.colormaps['RdBu_r'].copy(); cm.set_bad('white')
im=a.imshow(C,cmap=cm,vmin=-1,vmax=1,interpolation='nearest',aspect='auto'); a.set_xticks([]); a.set_yticks([]); so=ser[order]; e=0
for g in size.index: w=size[g]; a.add_patch(plt.Rectangle((e-.5,e-.5),w,w,fill=False,ec=INK,lw=.7)); e+=w
a.plot([-.5,n-.5],[-.5,n-.5],color=INK,lw=.8)
strip(f.add_axes([.045,.1,.018,.811]),lin[order],LC,True); strip(f.add_axes([.07,.917,.78,.018]),mat[order],MC,False)
f.text(.85,.955,'Shared controls (above diagonal)',ha='right',fontsize=9,fontweight='bold',color=SH); f.text(.07,.08,'Separate controls (below diagonal)',ha='left',fontsize=9,fontweight='bold',color=DJ,va='top')
f.text(.07,.955,'%d exposures, %d series'%(n,len(size)),fontsize=8.5); cb=f.colorbar(im,cax=f.add_axes([.875,.71,.017,.2])); cb.set_label('Profile similarity, ρ'); cb.outline.set_linewidth(.5)
f.legend(handles=[plt.Rectangle((0,0),1,1,fc=c,label=l) for l,c in LC.items()],title='cells (left)',title_fontsize=7.5,fontsize=7,loc='upper left',bbox_to_anchor=(.862,.67)); f.legend(handles=[plt.Rectangle((0,0),1,1,fc=c,label=l) for l,c in list(MC.items())+[('other',GREY)]],title='material (top)',title_fontsize=7.5,fontsize=7,loc='upper left',bbox_to_anchor=(.862,.45))
save(f,'Figure4_similarity_map')
# ---- Figure: program heat map + radars
Y=pd.DataFrame(YA.mean(1)/2+YB.mean(1)/2,columns=prog); Y=Y.fillna(Y.median()); rr=leaves_list(linkage(rk(Y.values),'average')); cc=leaves_list(linkage(np.corrcoef(Y.values.T),'average'))
def nmp(s):
    if s=='METAL_ION_RESPONSE': return 'Metal-ion response'
    t=s.replace('HALLMARK_','').replace('_',' ').capitalize()
    for x,y in [('Tnfa signaling via nfkb','TNFα via NF-κB'),('Il2 stat5','IL2–STAT5'),('Il6 jak stat3','IL6–JAK–STAT3'),('Mtorc1','mTORC1'),('P53','p53'),('Kras','KRAS'),('E2f','E2F'),('G2m','G2M'),('Myc','MYC'),('Uv ','UV '),('Dna','DNA'),('Pi3k akt mtor','PI3K–AKT–mTOR'),('Epithelial mesenchymal transition','EMT'),('Tgf','TGF'),('Reactive oxygen species pathway','Reactive oxygen species'),('Unfolded protein response','Unfolded protein')]: t=t.replace(x,y)
    return t
f=plt.figure(figsize=(183*MM,225*MM)); a=f.add_axes([.235,.43,.63,.525]); H=Y.values[np.ix_(rr,cc)].T; im=a.imshow(H,cmap='RdBu_r',vmin=-6,vmax=6,aspect='auto',interpolation='nearest'); a.set_yticks(range(len(cc))); a.set_yticklabels([nmp(prog[i]) for i in cc],fontsize=5.9); a.set_xticks([]); a.tick_params(length=0)
for k,(v,m,l) in enumerate(((lin,LC,'cells'),(mat,MC,'material'))): b=f.add_axes([.235,.959+.012*k,.63,.01]); strip(b,v[rr],m,False); f.text(.228,.964+.012*k,l,ha='right',va='center',fontsize=7)
f.text(.55,.424,'%d exposures'%n,ha='center',va='top',fontsize=8); cb=f.colorbar(im,cax=f.add_axes([.885,.8,.016,.15]),extend='both'); cb.set_label('Program score, z'); cb.outline.set_linewidth(.5)
f.legend(handles=[plt.Rectangle((0,0),1,1,fc=c,label=l) for l,c in LC.items()],fontsize=6.5,loc='upper left',bbox_to_anchor=(.87,.77),handlelength=1); f.legend(handles=[plt.Rectangle((0,0),1,1,fc=c,label=l) for l,c in list(MC.items())+[('other',GREY)]],fontsize=6.5,loc='upper left',bbox_to_anchor=(.87,.63),handlelength=1)
B=pd.read_csv('results4/ml_bench.csv'); B=B[(~B.scrambled)&B.tag.isna()]; G=B.groupby(['prog','split','controls']).auc.mean(); ps=G.xs(('random','shared'),level=(1,2)).sort_values().index.tolist(); cl=lambda v:np.r_[v,v[:1]]
a=f.add_axes([.135,.085,.29,.215],projection='polar'); th=np.linspace(0,2*np.pi,len(ps),endpoint=False)
for k,c,l in ((('random','shared'),SH,'random, shared'),(('random','disjoint'),DJ,'random, separate'),(('series','disjoint'),MID,'unseen, separate')): v=np.array([G[(p,)+k] for p in ps]); a.plot(cl(th),cl(v),color=c,lw=1.6,label=l); a.fill(cl(th),cl(v),color=c,alpha=.08)
a.plot(np.linspace(0,2*np.pi,200),[.5]*200,color=INK,lw=.8,ls=(0,(3,2))); a.set_ylim(.35,.8); a.set_yticks([.5,.65,.8]); a.set_yticklabels(['0.5','0.65','0.8'],fontsize=6); a.set_xticks(th); a.set_xticklabels([]); a.grid(color=GREY,lw=.4); a.spines['polar'].set_color(GREY)
for t,p in zip(th,ps): d=np.degrees(t); a.text(t,.82,nmp(p).replace(' signaling','').replace(' response','').replace(' homeostasis','').replace('Reactive oxygen species','ROS'),rotation=d if d<=90 or d>=270 else d+180,rotation_mode='anchor',ha='left' if d<=90 or d>=270 else 'right',va='center',fontsize=5.6)
f.legend(*a.get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,-.012),ncol=3,fontsize=7.5)
b=f.add_axes([.655,.095,.22,.175],projection='polar'); ml=['auc','bacc','mcc','ap']; W_=B.groupby(['split','controls'])[ml].mean(); t2=np.linspace(0,2*np.pi,4,endpoint=False)
for k,c in ((('random','shared'),SH),(('random','disjoint'),DJ),(('series','disjoint'),MID)): q=W_.loc[k]; v=np.array([(q.auc-.5)*2,(q.bacc-.5)*2,q.mcc,q.ap]).clip(-.05); b.plot(cl(t2),cl(v),color=c,lw=1.8); b.fill(cl(t2),cl(v),color=c,alpha=.1)
b.set_ylim(-.05,.45); b.set_yticks([0,.2,.4]); b.set_yticklabels(['0','0.2','0.4'],fontsize=6.5); b.set_xticks(t2); b.set_xticklabels(['AUC','Balanced\naccuracy','MCC','Average\nprecision'],fontsize=7); b.grid(color=GREY,lw=.4); b.spines['polar'].set_color(GREY); b.tick_params(pad=4); f.text(.765,.04,'Gain over chance; all 8 models',ha='center',fontsize=7)
for x,y,l,t in ((.02,.985,'a','Response of every exposure'),(.02,.375,'b','Prediction of each program'),(.56,.375,'c','Four accuracy measures')): f.text(x,y,l,fontsize=10.5,fontweight='bold',va='bottom'); f.text(x+.025,y,t,fontsize=8.5,fontweight='bold',va='bottom')
save(f,'Figure6_heatmap_radars'); print('heat figures done')
