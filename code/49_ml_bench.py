"""ML benchmark: 8 classifiers, nested CV, predicting direction of the atlas-conserved programs.
Design 2x2: split (random | series held out) x controls (train/test share controls | disjoint). Plus y-scrambling, feature-block ablation, SHAP stability."""
import os, json, numpy as np, pandas as pd, warnings, sys
os.environ['PYTHONWARNINGS']='ignore'; warnings.filterwarnings('ignore')
W=os.path.expandvars('$NANO_ROOT'); os.chdir(W)
if not os.path.exists('data/ml_targets.npz'):
    src=open('code/45_control_leakage.py').read().split("def run(split,r,same)")[0]; exec(src)
    np.savez('data/ml_targets.npz',X=Xv,YA=YA,YB=YB,series=np.array(series,dtype=str),feat=np.array(F.columns,dtype=str),prog=np.array(PROG,dtype=str))
os.makedirs('results4',exist_ok=True); z=np.load('data/ml_targets.npz'); X,YA,YB,series,feat,prog=z['X'],z['YA'],z['YB'],z['series'],z['feat'],z['prog']
from joblib import Parallel, delayed
from sklearn.model_selection import StratifiedKFold, GroupKFold, GridSearchCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.naive_bayes import GaussianNB
from sklearn.neighbors import KNeighborsClassifier
from sklearn.svm import SVC
from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import RandomForestClassifier, HistGradientBoostingClassifier, AdaBoostClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, matthews_corrcoef, average_precision_score
ST=pd.read_csv('data/ml_programs.csv').set_index('program'); T=[i for i,p in enumerate(prog) if p in ST.index and ST.loc[p,'q']<.05]
MOD={'Naive Bayes':(GaussianNB(),{'gaussiannb__var_smoothing':[1e-9,1e-3,1e-1]}),'Nearest neighbours':(KNeighborsClassifier(),{'kneighborsclassifier__n_neighbors':[3,7,15]}),'SVM':(SVC(),{'svc__C':[.3,3],'svc__gamma':['scale',.01]}),
 'Decision tree':(DecisionTreeClassifier(random_state=0),{'decisiontreeclassifier__max_depth':[3,6]}),'Random forest':(RandomForestClassifier(150,random_state=0),{'randomforestclassifier__min_samples_leaf':[1,4]}),
 'Gradient boosting':(HistGradientBoostingClassifier(max_iter=60,random_state=0),{'histgradientboostingclassifier__max_depth':[2,4]}),'AdaBoost':(AdaBoostClassifier(random_state=0),{'adaboostclassifier__n_estimators':[30,80]}),
 'Neural network':(MLPClassifier((32,),max_iter=250,random_state=0),{'mlpclassifier__alpha':[1e-2,1]})}
def score(m,Xt): return m.decision_function(Xt) if hasattr(m,'decision_function') else m.predict_proba(Xt)[:,1]
def task(name,j,r,split,same,Xu=X,scr=False,tag=''):
    a=YA[:,r,j]; b=a if same else YB[:,r,j]; ok=~np.isnan(a)&~np.isnan(b); Xo,ya,yb,g=Xu[ok],(a[ok]>0).astype(int),(b[ok]>0).astype(int),series[ok]
    if scr: ya=np.random.default_rng(100+r).permutation(ya); yb=ya if same else yb
    outer=StratifiedKFold(5,shuffle=True,random_state=r).split(Xo,ya) if split=='random' else GroupKFold(5).split(Xo,ya,g); s=np.full(len(ya),np.nan); pr=np.zeros(len(ya))
    for tr,te in outer:
        if len(np.unique(ya[tr]))<2: continue
        est,grid=MOD[name]; inner=list(StratifiedKFold(3,shuffle=True,random_state=0).split(Xo[tr],ya[tr])) if split=='random' else list(GroupKFold(3).split(Xo[tr],ya[tr],g[tr]))
        m=GridSearchCV(make_pipeline(StandardScaler(),est),grid,cv=inner,scoring='roc_auc',error_score=.5).fit(Xo[tr],ya[tr]); v=score(m,Xo[te]); s[te]=pd.Series(v).rank(pct=True); pr[te]=m.predict(Xo[te])
    return dict(model=name,prog=prog[j],rep=r,split=split,controls='shared' if same else 'disjoint',scrambled=scr,tag=tag,auc=roc_auc_score(yb,s),bacc=balanced_accuracy_score(yb,pr),mcc=matthews_corrcoef(yb,pr),ap=average_precision_score(yb,s)-yb.mean())
jobs=[(n,j,r,s,c) for n in MOD for j in T for r in range(2) for s in ['random','series'] for c in [True,False]]
print('exposures',len(X),'series',len(set(series)),'features',X.shape[1],'programs',len(T),'fits',len(jobs),flush=True)
res=Parallel(n_jobs=-1,verbose=0)(delayed(task)(*q) for q in jobs)
res+=Parallel(n_jobs=-1)(delayed(task)('Random forest',j,r,s,c,X,True) for j in T for r in range(2) for s in ['random','series'] for c in [True,False])
blk={'material':[i for i,f in enumerate(feat) if f.startswith(('mat_class','geometry')) or f in('size','coat')],'cell context':[i for i,f in enumerate(feat) if f.startswith(('lineage','organism','technology'))],'dose and time':[i for i,f in enumerate(feat) if f in('t','dose')],'medium':[i for i,f in enumerate(feat) if f=='prot']}
for k,ix in blk.items():
    Xd=np.delete(X,ix,1); res+=Parallel(n_jobs=-1)(delayed(task)('Random forest',j,r,s,False,Xd,False,'without '+k) for j in T for r in range(2) for s in ['random','series'])
D=pd.DataFrame(res); D.to_csv('results4/ml_bench.csv',index=False)
Q=D[(~D.scrambled)&(D.tag=='')]; print('\nMean AUC over programs'); print(Q.pivot_table(index='model',columns=['split','controls'],values='auc').round(3).to_string()); print('\nMCC'); print(Q.pivot_table(index='model',columns=['split','controls'],values='mcc').round(3).to_string())
print('\ny-scrambled RF AUC'); print(D[D.scrambled].groupby(['split','controls']).auc.agg(['mean','std']).round(3)); print('\nablation RF (disjoint controls)'); print(D[D.tag!=''].groupby(['split','tag']).auc.mean().round(3)); print(Q[(Q.model=='Random forest')&(Q.controls=='disjoint')].groupby('split').auc.mean().round(3))
import shap; imp=[]; us=np.unique(series)
for b in range(6):
    half=set(np.random.default_rng(b).permutation(us)[:len(us)//2])
    for h,mk in enumerate([np.isin(series,list(half)),~np.isin(series,list(half))]):
        v=np.zeros(X.shape[1])
        for j in T[:12]:
            y=YA[mk,0,j]>0
            if 3<y.sum()<len(y)-3:
                m=RandomForestClassifier(150,min_samples_leaf=4,random_state=0).fit(X[mk],y); sv=shap.TreeExplainer(m).shap_values(X[mk]); sv=sv[1] if isinstance(sv,list) else (sv[...,1] if sv.ndim==3 else sv); v+=np.abs(sv).mean(0)
        imp.append(dict(b=b,h=h,**dict(zip(feat,v/v.sum()))))
I=pd.DataFrame(imp); I.to_csv('results4/shap_split_half.csv',index=False); c=[I[(I.b==b)&(I.h==0)][list(feat)].T.iloc[:,0].corr(I[(I.b==b)&(I.h==1)][list(feat)].T.iloc[:,0],method='spearman') for b in range(6)]; print('\nSHAP importance rank agreement between disjoint halves of studies: mean rho %.2f (range %.2f-%.2f)'%(np.mean(c),min(c),max(c))); print(I[list(feat)].mean().sort_values(ascending=False).head(10).round(3).to_dict()); print('BENCH DONE')
