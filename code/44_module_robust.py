"""Robustness of the module block structure and of the immune-mechanics opposition (matched controls, unique genes)."""
import os, re, numpy as np, pandas as pd
src=open(os.path.expandvars('$NANO_ROOT/code/40_module_figure_test.py')).read().split("rng=np.random.default_rng(0); allg")[0]
exec(src); rng=np.random.default_rng(5)
D=contrasts(False); N=pseudo(); metal=np.array([re.match('Zn|Ni|Al|Ti',c[0]).group(0) for c in D.columns]); form=np.array([c[1] for c in D.columns]); time=np.array([c[2] for c in D.columns])
def key(X): s=stats(X,PU); return s['imm_mech_r'],s['within_minus_between'],s['effdim_std']
print('ALL exposed n=%d: imm-mech %.2f | within-between %.2f | effdim %.2f'%((D.shape[1],)+key(D))); print('NO exposure n=%d: %.2f | %.2f | %.2f'%((N.shape[1],)+key(N)))
for lab,v in [('metal',metal),('form',form),('time',time)]:
    for x in np.unique(v): print(f'leave out {lab} {x}: n={int((v!=x).sum())} imm-mech %.2f | w-b %.2f | effdim %.2f'%key(D.loc[:,v!=x]))
mag=np.sqrt((pd.DataFrame({k:D.loc[g].mean() for k,g in PU.items()})**2).mean(1)).values
for q in (.9,.75,.5):
    k_=mag<=np.quantile(mag,q); print('keep weakest',q,'n=',int(k_.sum()),'imm-mech %.2f | w-b %.2f | effdim %.2f'%key(D.loc[:,k_]))
sub=np.array([key(D.iloc[:,rng.choice(D.shape[1],N.shape[1],replace=False)]) for _ in range(500)]); print('exposed subsampled to n=33, median [2.5,97.5]:',[(round(float(np.median(sub[:,i])),2),np.percentile(sub[:,i],[2.5,97.5]).round(2).tolist()) for i in range(3)])
blk=np.array(['|'.join(map(str,c[:3])) for c in D.columns]); ub=np.unique(blk); B=[]
for _ in range(1000):
    ii=np.concatenate([np.where(blk==b)[0] for b in rng.choice(ub,len(ub))]); B.append(key(D.iloc[:,ii])[0])
print('imm-mech block-bootstrap 95% CI',np.percentile(B,[2.5,97.5]).round(2))
