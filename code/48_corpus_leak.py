"""Corpus-scale shared-control test. Expression: ARCHS4 counts (RNA-seq) and GEO series matrices (arrays).
Observed: similarity of two nanomaterial effects vs the same matched control group, (i) same control half, (ii) disjoint halves.
Null A (no biology): two pseudo-exposures and a control drawn from control replicates only. Theory: shared-control r = nt/(nt+nc) for pure noise, equal variance."""
import os, re, gzip, itertools, json, time, urllib.request, numpy as np, pandas as pd, scipy.stats as ss, warnings
warnings.filterwarnings('ignore')
B='/path/to/nanoatlas'; L=pd.read_csv(f'{B}/labels.csv.gz',dtype=str).fillna(''); bad={'GSE63806','GSE79766','GSE41041','GSE51186'}; L=L[~L.gse.isin(bad)]
gold=set(pd.read_csv(f'{B}/gold.csv',dtype=str).gse); rng=np.random.default_rng(7)
gmt={l.split('\t')[0]:l.rstrip('\n').split('\t')[2:] for l in open(f'{B}/h.all.gmt')}
def get(u):
    for i in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'geo-census/1.0'}),timeout=400).read()
        except Exception as e: time.sleep(4*(i+1))
def annot(gpl):
    p=f'{B}/counts/{gpl}.map.csv'
    if os.path.exists(p): return pd.read_csv(p,dtype=str).set_index('ID').sym
    t=get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=data')
    if not t: return None
    ls=t.decode('utf8','replace').split('\n')
    try: i=next(k for k,x in enumerate(ls) if x.startswith('!platform_table_begin'))
    except StopIteration: return None
    h=ls[i+1].rstrip('\r').split('\t'); low=[x.lower() for x in h]; c=next((low.index(x) for x in ['gene symbol','gene_symbol','symbol','genesymbol','ilmn_gene','gene_name','orf'] if x in low),None); ga=low.index('gene_assignment') if 'gene_assignment' in low else None; out={}
    if c is None and ga is None: return None
    for x in ls[i+2:]:
        if x.startswith('!'): break
        v=x.rstrip('\r').split('\t')
        if c is not None: s=v[c] if c<len(v) else ''; s=re.split(r' ?/// ?|;|,',s)[0].strip()
        else:
            q=v[ga].split(' // ') if ga<len(v) else []; s=q[1].strip() if len(q)>1 else ''
        if s and s!='---': out[v[0]]=s.upper()
    if len(out)<3000: return None
    pd.DataFrame(dict(ID=list(out),sym=list(out.values()))).to_csv(p,index=False); return pd.Series(out)
def load_array(g,d):
    X=[]
    for f in d.file.unique():
        with gzip.open(f'{B}/matrix/{f}','rt',errors='replace') as fh:
            for line in fh:
                if line.startswith('!series_matrix_table_begin'): break
            M=pd.read_csv(fh,sep='\t',index_col=0,comment='!',low_memory=False,na_values=['null','NULL',''])
        M.index=M.index.astype(str); M.columns=[c.strip('"') for c in M.columns]; a=annot(d[d.file==f].gpl.iloc[0])
        if a is None: continue
        M=M[M.index.isin(a.index)].apply(pd.to_numeric,errors='coerce'); M=M.groupby(a.loc[M.index].values).mean(); X.append(M)
    if not X: return None
    X=pd.concat(X,axis=1,join='inner')
    if np.nanpercentile(X.values,99)>40: X=np.log2(X.clip(lower=0)+1)
    return X
def load_rna():
    import fsspec,h5py; D={}
    for sp in ['human','mouse']:
        p=f'{B}/counts/{sp}_labelled.pkl'
        if os.path.exists(p): D[sp]=pd.read_pickle(p); continue
        z=np.load(f'{B}/counts/{sp}_idx.npz',allow_pickle=True); f=h5py.File(fsspec.open(f'https://s3.amazonaws.com/mssm-data/{sp}_gene_v2.5.h5',block_size=2**18,cache_type='blockcache',cache_options=dict(maxblocks=1024)).open(),'r')
        sy=[x.decode().upper() for x in f['meta/genes/symbol'][:]]; M=np.stack([f['data/expression'][:,i] for i in z['idx']],1); X=pd.DataFrame(M,index=sy,columns=[str(x) for x in z['gsm']]).groupby(level=0).sum(); X.to_pickle(p); D[sp]=X
    return D
R=load_rna(); print('RNA-seq loaded',{k:v.shape for k,v in R.items()},flush=True)
def matrix(g,d):
    for sp,X in R.items():
        c=[x for x in d.gsm if x in X.columns]
        if len(c)>=6:
            Y=X[c]; Y=Y.loc[:,Y.sum()>1e6]
            if Y.shape[1]<6: return None,''
            Y=np.log2(Y/Y.sum()*1e6+1); return Y[(Y>1).mean(axis=1)>=.3],'RNA-seq'
    if (d.has_table=='True').any(): return load_array(g,d),'array'
    return None,''
pair=[];null=[];stat={}
for g,d in L.groupby('gse'):
    try: X,kind=matrix(g,d)
    except Exception as e: stat[g]='error '+type(e).__name__; continue
    if X is None: stat[g]='no usable matrix'; continue
    X=X.dropna(); X=X.loc[X.std(axis=1)>0]
    if len(X)<4000: stat[g]='too few genes'; continue
    pos={k:i for i,k in enumerate(X.index)}; S=[[pos[x] for x in v if x in pos] for v in gmt.values()]; S=[v for v in S if len(v)>=8]; V=X.values; col={c:i for i,c in enumerate(X.columns)}
    def pr(e): m,s=e.mean(),e.std()+1e-12; return np.array([(e[v].mean()-m)/(s/np.sqrt(len(v))) for v in S])
    mu=lambda c:V[:,[col[x] for x in c]].mean(1)
    gene=lambda a,b:np.corrcoef(a,b)[0,1]; prog=lambda a,b:ss.spearmanr(pr(a),pr(b))[0]
    G={k:[x for x in v if x in col] for k,v in d.groupby('group').gsm}; used=0
    for cg,q in d[d.role=='nano'].groupby('matched_ctrl'):
        C=G.get(cg,[]); N=[k for k in q.group.unique() if len(G[k])>=2]
        if len(C)>=2 and len(N)>=2:
            prs=list(itertools.combinations(N,2)); prs=[prs[i] for i in rng.permutation(len(prs))[:15]]
            for a,b in prs:
                A_,B_=mu(G[a]),mu(G[b]); h=len(C)//2; o=[]
                for _ in range(10):
                    p=list(rng.permutation(C)); c1,c2=mu(p[:h]),mu(p[h:2*h]); o.append((gene(A_-c1,B_-c1),gene(A_-c1,B_-c2),prog(A_-c1,B_-c1),prog(A_-c1,B_-c2)))
                o=np.nanmean(o,0); c=mu(C); pair.append(dict(gse=g,kind=kind,new=g not in gold,nc=len(C),nt=min(len(G[a]),len(G[b])),a=a[:80],b=b[:80],g_full=gene(A_-c,B_-c),g_same=o[0],g_disj=o[1],p_full=prog(A_-c,B_-c),p_same=o[2],p_disj=o[3])); used+=1
    for cg in d[d.role=='control'].group.unique():      # control-only null
        C=G[cg]
        if len(C)>=4:
            k=len(C)//4; o=[]
            for _ in range(20):
                p=list(rng.permutation(C)); a,b,c1,c2=[mu(p[i*k:(i+1)*k]) for i in range(4)]; o.append((gene(a-c1,b-c1),gene(a-c1,b-c2),prog(a-c1,b-c1),prog(a-c1,b-c2)))
            o=np.nanmean(o,0); null.append(dict(gse=g,kind=kind,nc=len(C),k=k,g_same=o[0],g_disj=o[1],p_same=o[2],p_disj=o[3]))
    stat[g]=f'ok, {used} pairs' if used else 'matrix ok, <2 nano groups per control'
    print(g,kind,X.shape,stat[g],flush=True)
P=pd.DataFrame(pair);N=pd.DataFrame(null);P.to_csv(f'{B}/out/corpus_pairs.csv',index=False);N.to_csv(f'{B}/out/corpus_null.csv',index=False);pd.Series(stat).to_csv(f'{B}/out/corpus_status.csv')
print('\nSTATUS',pd.Series(stat).str.replace(r'\d+ pairs','pairs',regex=True).value_counts().to_dict())
def summ(Q,t):
    M=Q.groupby('gse')[['g_full','g_same','g_disj','p_full','p_same','p_disj']].mean(); bs=lambda v:np.percentile([rng.choice(v,len(v)).mean() for _ in range(5000)],[2.5,97.5]).round(2)
    print(f'\n{t}: pairs {len(Q)}, series {len(M)}'); [print('  ',c,'%.2f'%M[c].mean(),bs(M[c].values)) for c in M]
    print('   program drop same->disjoint p = %.1e | gene drop p = %.1e'%(ss.wilcoxon(M.p_same,M.p_disj).pvalue,ss.wilcoxon(M.g_same,M.g_disj).pvalue))
summ(P,'ALL'); [summ(P[P.new==v],n) for v,n in [(True,'NEW series only'),(False,'curated series')] if P[P.new==v].gse.nunique()>5]; [summ(P[P.kind==k],k) for k in P.kind.unique() if P[P.kind==k].gse.nunique()>5]
M=N.groupby('gse')[['g_same','g_disj','p_same','p_disj']].mean(); print('\nCONTROL-ONLY NULL (no exposure), series',len(M),M.mean().round(3).to_dict(),'| theory for equal sizes: shared 0.50, disjoint 0.00')
