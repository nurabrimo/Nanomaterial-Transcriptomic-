"""Does the 'coordinated modules / low-dimensional response' figure hold? GSE246159.
Compare pooled vs block-matched controls; remove shared genes between sets; compare with (i) size- and expression-agnostic random gene sets,
(ii) control-vs-control pseudo-exposures, so that structure present without any exposure is not credited to nanomaterials."""
import os, gzip, json, pickle, itertools, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
W=os.path.expandvars('$NANO_ROOT'); os.chdir(W); G='data/geo/GSE246159/'
meta={}
with gzip.open(G+'GSE246159_series_matrix.txt.gz','rt',errors='replace') as fh:
    for line in fh:
        if line.startswith('!Sample_title'): title=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
        if line.startswith('"ID_REF"'): gsm=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]; break
    X=pd.read_csv(fh,sep='\t',header=None,index_col=0,comment='!',na_values=['','null','NA'])
X.columns=gsm; X.index=X.index.astype(str).str.strip('"')
S=pd.DataFrame(dict(title=title),index=gsm).join(pd.Series(title,index=gsm).str.extract(r'^(?P<mat>[A-Za-z0-9]+?)(?:_(?P<form>NP|MP))?_(?P<dose>[\d.]+)ug_(?P<time>\d+)H_(?P<rep>\d+)$'))
S['form']=S.form.fillna('ion'); S['dose']=S.dose.astype(float); S['time']=S.time.astype(float)
ann=pd.read_csv(G+'GPL21163.txt',sep='\t',skiprows=18,low_memory=False,usecols=['ID','CONTROL_TYPE','GENE_SYMBOL']).dropna(subset=['GENE_SYMBOL']); ann=ann[ann.CONTROL_TYPE.astype(str)=='FALSE']
Xg=X.reindex(ann.ID).astype(float); Xg.index=ann.GENE_SYMBOL.str.upper().values; Xg=Xg.groupby(level=0).mean().dropna()
gmt=lambda f:{l.split('\t')[0]:l.rstrip('\n').split('\t')[2:] for l in open(f)}
H=gmt('data/genesets/h.all.gmt'); BP=gmt('data/genesets/c5.go.bp.gmt'); RE=gmt('data/genesets/c2.cp.reactome.gmt')
h=lambda s:H['HALLMARK_'+s]
def pick(*n):
    k=next(x for x in n if x in BP); print('set used:',k); return k
P={'TNFA':h('TNFA_SIGNALING_VIA_NFKB'),'INFL':h('INFLAMMATORY_RESPONSE'),'IFNG':h('INTERFERON_GAMMA_RESPONSE'),'IFNA':h('INTERFERON_ALPHA_RESPONSE'),'COMPL':h('COMPLEMENT'),'IL6':h('IL6_JAK_STAT3_SIGNALING'),
 'ACTINCYTO':BP[pick('GOBP_ACTIN_CYTOSKELETON_ORGANIZATION','GOBP_REGULATION_OF_ACTIN_FILAMENT_BASED_PROCESS','GOBP_ACTIN_FILAMENT_BASED_PROCESS')],'ECM':RE['REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION'],'ADH':BP[pick('GOBP_CELL_SUBSTRATE_ADHESION','GOBP_CELL_MATRIX_ADHESION')],'EMT':h('EPITHELIAL_MESENCHYMAL_TRANSITION'),'APJ':h('APICAL_JUNCTION'),'ACTINFIL':BP[pick('GOBP_ACTIN_FILAMENT_ORGANIZATION','GOBP_ACTIN_FILAMENT_BUNDLE_ORGANIZATION')],'MIGR':BP[pick('GOBP_CELL_MIGRATION','GOBP_EPITHELIAL_CELL_MIGRATION','GOBP_AMEBOIDAL_TYPE_CELL_MIGRATION','GOBP_POSITIVE_REGULATION_OF_CELL_MIGRATION')],
 'HYP':h('HYPOXIA'),'ROS':h('REACTIVE_OXYGEN_SPECIES_PATHWAY'),'UPR':h('UNFOLDED_PROTEIN_RESPONSE'),'P53':h('P53_PATHWAY'),'APOP':h('APOPTOSIS'),'DNA':h('DNA_REPAIR'),
 'CHOL':h('CHOLESTEROL_HOMEOSTASIS'),'FA':h('FATTY_ACID_METABOLISM'),'OX':h('OXIDATIVE_PHOSPHORYLATION'),'XENO':h('XENOBIOTIC_METABOLISM')}
mod=['imm']*6+['mech']*7+['stress']*6+['metab']*4; names=list(P); idx=set(Xg.index)
P={k:[g for g in dict.fromkeys(v) if g in idx] for k,v in P.items()}
cnt=pd.Series([g for v in P.values() for g in v]).value_counts(); PU={k:[g for g in v if cnt[g]==1] for k,v in P.items()}
def contrasts(pooled):
    C={}
    for (m,f,t),g in S.groupby(['mat','form','time']):
        c=S.index[(S.dose==0)&(S.time==t)] if pooled else g.index[g.dose==0]
        for d,e in g[g.dose>0].groupby('dose'):
            if len(e)>=2 and len(c)>=2: C[(m,f,t,d)]=Xg[e.index].mean(1)-Xg[c].mean(1)
    return pd.DataFrame(C)
def pseudo():   # each control block against the other control blocks of the same time: no exposure at all
    C={}
    for (m,f,t),g in S[S.dose==0].groupby(['mat','form','time']):
        o=S.index[(S.dose==0)&(S.time==t)&~S.index.isin(g.index)]; C[(m,f,t)]=Xg[g.index].mean(1)-Xg[o].mean(1)
    return pd.DataFrame(C)
def stats(D,sets):
    Z=pd.DataFrame({k:D.loc[v].mean() for k,v in sets.items()}); R=np.corrcoef(Z.values.T); ev=np.linalg.eigvalsh(np.cov(((Z-Z.mean())/Z.std()).values.T))[::-1]; ev=ev/ev.sum()
    evc=np.linalg.eigvalsh(np.cov(Z.values.T))[::-1]; evc=evc/evc.sum()
    out=dict(effdim_std=1/np.sum(ev**2),pc1_std=ev[0],effdim_cov=1/np.sum(evc**2),pc1_cov=evc[0])
    iu=[(i,j) for i in range(len(mod)) for j in range(i)]; w=np.mean([R[i,j] for i,j in iu if mod[i]==mod[j]]); b=np.mean([R[i,j] for i,j in iu if mod[i]!=mod[j]])
    for m in ['imm','mech','stress','metab']: out['r_'+m]=np.mean([R[i,j] for i,j in iu if mod[i]==mod[j]==m])
    out['within_minus_between']=w-b
    im=[i for i in range(23) if mod[i]=='imm']; me=[i for i in range(23) if mod[i]=='mech']; out['imm_mech_r']=float(np.mean([R[i,j] for i in im for j in me])); return out
rng=np.random.default_rng(0); allg=np.array(Xg.index); res={}
for nm,D in [('pooled',contrasts(True)),('matched',contrasts(False)),('no_exposure',pseudo())]:
    res[nm+'|original']=dict(n=D.shape[1],**stats(D,P)); res[nm+'|unique genes']=dict(n=D.shape[1],**stats(D,PU))
    nul=[stats(D,{k:list(rng.choice(allg,len(v),replace=False)) for k,v in P.items()}) for _ in range(200)]
    res[nm+'|random sets (median of 200)']=dict(n=D.shape[1],**pd.DataFrame(nul).median().to_dict())
    # programme-label permutation for block structure
    obs=res[nm+'|unique genes']['within_minus_between']; base=list(mod); c=0
    for _ in range(2000):
        mod[:]=list(rng.permutation(base)); c+=stats(D,PU)['within_minus_between']>=obs
    mod[:]=base; res[nm+'|unique genes']['p_block_labelperm']=(c+1)/2001
T=pd.DataFrame(res).T.round(3); pd.set_option('display.width',250); print(T.to_string()); T.to_csv('results4/module_figure_test.csv')
print('genes kept after removing shared:',{k:(len(P[k]),len(PU[k])) for k in P})
