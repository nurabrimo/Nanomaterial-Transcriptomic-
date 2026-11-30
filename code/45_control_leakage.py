"""(1) particle-vs-ion similarity with shared vs disjoint controls (atlas). (2) How much of random-split ML accuracy is control leakage?
ML targets: 51 program scores per exposure. Same exposures, descriptors and folds; only the control half used for training vs test targets changes."""
import os, json, itertools, numpy as np, pandas as pd, scipy.stats as ss, warnings
warnings.filterwarnings('ignore')
W=os.path.expandvars('$NANO_ROOT'); os.chdir(W)
src=open('code/43_split_control.py').read(); exec(src.split("rng=np.random.default_rng(11)")[0].replace("V=E[E.system=='In vitro']","V=E[E.system=='In vitro']"))
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold, GroupKFold
from sklearn.metrics import roc_auc_score
rng=np.random.default_rng(3); A=pd.read_csv('results/atlas_annot.csv',index_col=0)
Va=A[(A.system=='In vitro')&(((A.role=='ENM')&~A.cotreatment)|(A.mat_class=='ionic control'))]; R_=10; rec=[]; ion=[]
for ds,ve in Va.groupby('dataset'):
    dd=glob.glob(f'{ROOT}/*/*/{ds}_files')
    if not dd: continue
    dd=dd[0]; fl=os.listdir(dd); meta=pd.read_csv(f'{dd}/'+[f for f in fl if 'metadata' in f.lower()][0],sep='\t',dtype=str)
    X=pd.read_csv(f'{dd}/'+[f for f in fl if f.startswith('Normalized_Expression')][0],sep='\t',index_col=0)
    idc=max(meta.columns,key=lambda c:meta[c].isin(X.columns).sum())
    if meta[idc].isin(X.columns).sum()<4: continue
    meta=meta[meta[idc].isin(X.columns)].drop_duplicates(idc)
    X.index=X.index.astype(str).str.replace(r'\.\d+$','',regex=True); pre=max(maps,key=lambda p:X.index.str.startswith(p).sum()); X=X[X.index.isin(maps[pre])]; X=X.groupby(X.index.map(maps[pre])).mean().astype(float)
    if np.nanmax(X.values)>60: X=np.log2(X.clip(lower=0)+1)
    X=X.dropna(); pos={g:i for i,g in enumerate(X.index)}; SETIDX={p:[pos[g] for g in sets[p] if g in pos] for p in PROG}
    key=ve.reset_index().drop_duplicates('group').set_index('group')
    for t,mt in meta.groupby('time_point'):
        ctrl=mt[mt.treatment.str.strip().str.lower().eq('control')]
        if len(ctrl) and ctrl.group.nunique()>1: ctrl=ctrl[ctrl.group==ctrl.group.value_counts().index[0]]
        c=ctrl[idc].tolist()
        if len(c)<2: continue
        G={g:X[mg[idc]].mean(1) for g,mg in mt[mt.group.isin(key.index)].groupby('group') if len(mg)>=2}
        if not G: continue
        h=len(c)//2; SP=[list(rng.permutation(c)) for _ in range(R_)]
        PA={g:[prof(m-X[q[:h]].mean(1)) for q in SP] for g,m in G.items()}; PB={g:[prof(m-X[q[h:2*h]].mean(1)) for q in SP] for g,m in G.items()}
        for g in G:
            if key.loc[g,'role']=='ENM': rec.append(dict(id=f'{ds}|{g}',ds=ds,contrast=key.loc[g,'key' if 'key' in key else 'index'] if ('key' in key or 'index' in key) else g,A=np.array(PA[g]),B=np.array(PB[g])))
        I=[g for g in G if key.loc[g,'mat_class']=='ionic control']; N=[g for g in G if key.loc[g,'role']=='ENM']
        for i in I:
            for n in N: ion.append(dict(ds=ds,t=t,ion=i,np=n,shared=np.mean([rho(a,b) for a,b in zip(PA[i],PA[n])]),disjoint=np.mean([rho(a,b) for a,b in zip(PA[i],PB[n])])))
IO=pd.DataFrame(ion); IO.to_csv('results4/ion_split_control.csv',index=False); g=IO.groupby('ds')[['shared','disjoint']].agg(['mean']); g.columns=['shared','disjoint']; g['pairs']=IO.groupby('ds').size()
print('=== particle vs dissolved salt, atlas (same-size control halves)'); print(g.round(2).to_string()); print('study means: shared %.2f | disjoint %.2f | n studies %d'%(g.shared.mean(),g.disjoint.mean(),len(g)))
# ---- ML
ids=[r['id'] for r in rec]; D=A.loc[A.index.isin(Va.index)].copy(); D['id']=D.dataset+'|'+D.group; D=D.drop_duplicates('id').set_index('id').loc[ids]; series=D.dataset.str.split('_').str[0].values
F=pd.get_dummies(D[['lineage','mat_class','geometry','organism','technology']].astype(str)).astype(float); F['t']=np.log10(D.time_h.clip(lower=.5)).fillna(1.4); F['dose']=D.dose_rank.fillna(.5); ls=np.log10(D.size_nm); F['size']=ls.fillna(ls.median()); F['coat']=D.coated.fillna(.5); F['prot']=D.protein_medium.fillna(.5)
Xv=F.values.astype(float); YA=np.stack([r['A'] for r in rec]); YB=np.stack([r['B'] for r in rec]); fill=lambda Y:np.where(np.isnan(Y),np.nanmedian(Y,axis=0),Y)
def run(split,r,same):
    a,b=fill(YA[:,r]),fill(YB[:,r]); P=np.zeros_like(a); T=a if same else b
    it=KFold(10,shuffle=True,random_state=r).split(Xv) if split=='random' else GroupKFold(10).split(Xv,groups=series)
    for tr,te in it:
        m,s=a[tr].mean(0),a[tr].std(0)+1e-9; P[te]=RandomForestRegressor(200,min_samples_leaf=3,max_features=.5,random_state=r,n_jobs=-1).fit(Xv[tr],(a[tr]-m)/s).predict(Xv[te])*s+m
    return np.nanmedian([rho(T[:,j],P[:,j]) for j in range(T.shape[1])]), np.nanmedian([roc_auc_score(T[:,j]>0,P[:,j]) for j in range(T.shape[1]) if 0<(T[:,j]>0).sum()<len(T)])
print('\n=== ML, n exposures',len(ids),'datasets',D.dataset.nunique(),'GEO/AE series',len(set(series))); out=[]
for split in ['random','series-held-out']:
    for same in [True,False]:
        q=np.array([run(split,r,same) for r in range(R_)]); out.append(dict(split=split,controls='train and test share controls' if same else 'disjoint controls',rho=q[:,0].mean(),rho_sd=q[:,0].std(),auc=q[:,1].mean(),auc_sd=q[:,1].std()))
O=pd.DataFrame(out); print(O.round(3).to_string()); O.to_csv('results4/ml_control_leakage.csv',index=False)
rel=[np.nanmedian([rho(fill(YA[:,r])[:,j],fill(YB[:,r])[:,j]) for j in range(YA.shape[2])]) for r in range(R_)]; print('ceiling: same exposure, control half A vs B, median program rho = %.2f'%np.mean(rel))
