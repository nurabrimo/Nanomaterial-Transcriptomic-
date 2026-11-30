"""Headline claim re-tested without shared controls. For each cell-culture study: two materials (different class) compared at the same time point with
 (a) the same controls, (b) disjoint random halves of the controls. Cross-study pairs (same class / different class) use the same logFC-profile method.
 Null: two disjoint control halves versus disjoint other halves (no exposure). Unit of inference = study."""
import os, glob, json, pickle, itertools, numpy as np, pandas as pd, scipy.stats as ss, warnings
warnings.filterwarnings('ignore')
W=os.path.expandvars('$NANO_ROOT'); os.chdir(W); ROOT='data/enm/ENM_public_data'
E=pd.read_csv('results2/enm_final.csv',index_col=0); V=E[E.system=='In vitro']; sets=pickle.load(open('results2/genesets.pkl','rb')); PROG=json.load(open('results2/programs.json'))['PROG']
hs=pd.read_csv('data/biomart/human.tsv',sep='\t').dropna(subset=['Gene name']); maps={'ENSG':dict(zip(hs['Gene stable ID'],hs['Gene name']))}
for pre,f in [('ENSMUSG','mmusculus'),('ENSRNOG','rnorvegicus')]:
    d=pd.read_csv(f'data/biomart/{f}.tsv',sep='\t').dropna(subset=['Human gene name']); d=d[d['Human homology type']=='ortholog_one2one']; maps[pre]=dict(zip(d['Gene stable ID'],d['Human gene name']))
def prof(d):
    m,s=d.mean(),d.std(); out={}
    for p in PROG:
        g=SETIDX[p]; out[p]=(d.iloc[g].mean()-m)/(s/np.sqrt(len(g))) if len(g)>=5 else np.nan
    return pd.Series(out)
rho=lambda a,b: ss.spearmanr(a,b,nan_policy='omit')[0]
rng=np.random.default_rng(11); within=[]; units={}; info=[]; null=[]
for ds,ve in V.groupby('dataset'):
    dd=glob.glob(f'{ROOT}/*/*/{ds}_files')
    if not dd: info.append((ds,'no folder')); continue
    dd=dd[0]; fl=os.listdir(dd); meta=pd.read_csv(f'{dd}/'+[f for f in fl if 'metadata' in f.lower()][0],sep='\t',dtype=str)
    X=pd.read_csv(f'{dd}/'+[f for f in fl if f.startswith('Normalized_Expression')][0],sep='\t',index_col=0)
    idc=max(meta.columns,key=lambda c:meta[c].isin(X.columns).sum())
    if meta[idc].isin(X.columns).sum()<4: info.append((ds,'samples not matched')); continue
    meta=meta[meta[idc].isin(X.columns)].drop_duplicates(idc)
    X.index=X.index.astype(str).str.replace(r'\.\d+$','',regex=True); pre=max(maps,key=lambda p:X.index.str.startswith(p).sum()); X=X[X.index.isin(maps[pre])]; X=X.groupby(X.index.map(maps[pre])).mean().astype(float)
    if np.nanmax(X.values)>60: X=np.log2(X.clip(lower=0)+1)
    X=X.dropna(); pos={g:i for i,g in enumerate(X.index)}; SETIDX={p:[pos[g] for g in sets[p] if g in pos] for p in PROG}
    cls=ve.groupby('group').mat_class.first()
    for t,mt in meta.groupby('time_point' if 'time_point' in meta else (lambda x:0)):
        ctrl=mt[mt.treatment.str.strip().str.lower().eq('control')]
        if ctrl.group.nunique()>1: ctrl=ctrl[ctrl.group==ctrl.group.value_counts().index[0]]
        c=ctrl[idc].tolist()
        if len(c)<2: continue
        ex={}
        for g,mg in mt[mt.group.isin(cls.index)].groupby('group'):
            if len(mg)>=2: ex.setdefault(cls[g],[]).append(mg[idc].tolist())
        if not ex: continue
        em={k:pd.concat([X[s].mean(1) for s in v],axis=1).mean(1) for k,v in ex.items()}; cm=X[c].mean(1)
        for k in em: units.setdefault((ds,k,ve.lineage.iloc[0]),[]).append(prof(em[k]-cm))
        if len(c)>=2:
            for a,b in itertools.combinations(em,2):
                sh=rho(prof(em[a]-cm),prof(em[b]-cm)); hs_,dj,sm=[],[],[]
                for _ in range(30):
                    q=list(rng.permutation(c)); h=len(c)//2; c1,c2=X[q[:h]].mean(1),X[q[h:2*h]].mean(1)
                    dj.append(rho(prof(em[a]-c1),prof(em[b]-c2))); sm.append(rho(prof(em[a]-c1),prof(em[b]-c1)))
                within.append(dict(ds=ds,t=t,a=a,b=b,n_ctrl=len(c),shared_all=sh,same_half=np.mean(sm),disjoint=np.mean(dj)))
    info.append((ds,'ok'))
WI=pd.DataFrame(within); WI.to_csv('results4/split_control_pairs.csv',index=False)
U={k:pd.concat(v,axis=1).mean(1) for k,v in units.items()}; K=list(U); rows=[]
for i,j in itertools.combinations(range(len(K)),2):
    a,b=K[i],K[j]
    if a[0].split('_')[0]==b[0].split('_')[0]: continue   # same GEO series counts as the same study
    rows.append(dict(a=a[0],b=b[0],same_class=a[1]==b[1],same_lin=a[2]==b[2],rho=rho(U[a],U[b])))
CR=pd.DataFrame(rows); CR.to_csv('results4/cross_study_pairs.csv',index=False)
print(pd.Series([x[1] for x in info]).value_counts().to_dict(), [x for x in info if x[1]!='ok'])
S=WI.groupby('ds')[['shared_all','same_half','disjoint','n_ctrl']].mean(); print('\nwithin-study pairs:',len(WI),'studies:',len(S)); print(S.round(2).to_string())
bs=lambda v:np.percentile([rng.choice(v,len(v)).mean() for _ in range(5000)],[2.5,97.5]).round(2)
for c in ['shared_all','same_half','disjoint']: print(f'{c:11s} study-mean {S[c].mean():.2f} CI {bs(S[c].values)}  positive {(S[c]>0).sum()}/{len(S)}')
print('drop same_half->disjoint, Wilcoxon p =',round(ss.wilcoxon(S.same_half,S.disjoint).pvalue,4) if len(S)>5 else 'n/a')
sc,dc=CR[CR.same_class].rho,CR[~CR.same_class].rho; print(f'cross-study same class {sc.mean():.3f} (n={len(sc)}) | different class {dc.mean():.3f} (n={len(dc)})')
# study-level test: within-study disjoint vs that study's own cross-study similarity
o=[]
for ds in S.index:
    r=CR[(CR.a==ds)|(CR.b==ds)]; o.append((S.loc[ds,'disjoint'],r.rho.mean()))
o=np.array(o); print('paired by study: disjoint within %.2f vs own cross-study %.2f, higher in %d/%d, Wilcoxon p=%.4f'%(o[:,0].mean(),o[:,1].mean(),(o[:,0]>o[:,1]).sum(),len(o),ss.wilcoxon(o[:,0],o[:,1]).pvalue))
