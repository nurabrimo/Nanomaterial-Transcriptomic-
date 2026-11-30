"""Real values for the worked example in Figure 1 (GSE117056: HepG2, 8 controls, CeO2 and TiO2)."""
import os,glob,numpy as np,pandas as pd
os.chdir(os.path.expandvars('$NANO_ROOT')); d=glob.glob('data/enm/ENM_public_data/*/*/GSE117056_files')[0]
m=pd.read_csv(d+'/GSE117056_metadata.txt',sep='\t',dtype=str); X=pd.read_csv(d+'/Normalized_Expression_Matrix_GSE117056.txt',sep='\t',index_col=0).astype(float)
idc=max(m.columns,key=lambda c:m[c].isin(X.columns).sum()); g=lambda n:[x for x in m[m.group==n][idc] if x in X.columns]
C,A,B=g('control'),g('CeO2_Alfa_Aesar_high'),g('TiO2_Acros_high'); X=X.dropna(); X=X.loc[X.std(axis=1)>0]; mu=lambda c:X[c].mean(axis=1).values; r=lambda a,b:np.corrcoef(a,b)[0,1]
rng=np.random.default_rng(0); SP=[list(rng.permutation(C)) for _ in range(200)]; h=len(C)//2
S=[(r(mu(A)-mu(q[:h]),mu(B)-mu(q[:h])),r(mu(A)-mu(q[:h]),mu(B)-mu(q[h:]))) for q in SP]; N=[(r(mu(q[:2])-mu(q[4:6]),mu(q[2:4])-mu(q[4:6])),r(mu(q[:2])-mu(q[4:6]),mu(q[2:4])-mu(q[6:8]))) for q in SP]
S,N=np.array(S),np.array(N); print('genes',len(X),'n A,B,C',len(A),len(B),len(C)); print('A vs B: shared %.2f separate %.2f (200 splits, sd %.2f, %.2f)'%(*S.mean(0),*S.std(0))); print('control-only 2 v 2: shared %.2f separate %.2f'%tuple(N.mean(0)))
i=int(np.argmin(np.abs(S-S.mean(0)).sum(1))); j=int(np.argmin(np.abs(N-N.mean(0)).sum(1))); print('representative splits (closest to the mean):',S[i].round(2),N[j].round(2))
q=SP[i]; z=SP[j]; eff=dict(As=mu(A)-mu(q[:h]),Bs=mu(B)-mu(q[:h]),Bd=mu(B)-mu(q[h:])); pn=dict(a=mu(z[:2])-mu(z[4:6]),bs=mu(z[2:4])-mu(z[4:6]),bd=mu(z[2:4])-mu(z[6:8]))
top=np.argsort(-np.abs(eff['As']))[:400]; pick=np.sort(rng.choice(top,16,replace=False)); cols=q[:h]+q[h:]+A[:4]+B[:4]; Z=X[cols].values[pick]; Z=(Z-Z.mean(1,keepdims=True))/Z.std(1,keepdims=True); o=np.argsort(Z[:,8:].mean(1)-Z[:,:8].mean(1))
np.savez('results4/fig1_example.npz',Z=Z[o],E=np.stack([eff[k][pick][o] for k in('As','Bs','Bd')],1),S=S[i],N=N[j],Sm=S.mean(0),Nm=N.mean(0),**{'p_'+k:v for k,v in pn.items()}); print('matrix',Z.shape,'saved')
