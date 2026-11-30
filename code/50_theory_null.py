"""Control-only test of r = nt/(nt+nc): vary sizes of two pseudo-exposed groups (nt each) and one shared control group (nc), drawn from real control replicates."""
src=open('/path/to/nanoatlas/code/48_corpus_leak.py').read().split("pair=[];null=[];stat={}")[0]; exec(src)
rows=[]
for g,d in L[L.role=='control'].groupby('gse'):
    big=d.groupby('group').gsm.nunique(); big=big[big>=6]
    if big.empty: continue
    try: X,kind=matrix(g,L[L.gse==g])
    except Exception: continue
    if X is None: continue
    X=X.dropna(); X=X.loc[X.std(axis=1)>0]
    for cg in big.index:
        C=[x for x in d[d.group==cg].gsm.unique() if x in X.columns]; n=len(C)
        if n<6: continue
        V=X[C].values
        for nt in (1,2,3,4):
            for nc in (1,2,3,4,6,8,12):
                if 2*nt+nc>n: continue
                o=[]
                for _ in range(40):
                    p=rng.permutation(n); a,b,c=V[:,p[:nt]].mean(1),V[:,p[nt:2*nt]].mean(1),V[:,p[2*nt:2*nt+nc]].mean(1); o.append(np.corrcoef(a-c,b-c)[0,1])
                rows.append(dict(gse=g,kind=kind,n=n,nt=nt,nc=nc,obs=np.mean(o),theory=nt/(nt+nc)))
D=pd.DataFrame(rows); D.to_csv(f'{B}/out/theory_null.csv',index=False); print('THEORY rows',len(D),'series',D.gse.nunique()); Q=D.groupby(['nt','nc']).agg(series=('gse','nunique'),obs=('obs','mean'),theory=('theory','first')).round(3); print(Q.to_string()); print('r=%.3f, mean abs error=%.3f'%(np.corrcoef(Q.obs,Q.theory)[0,1],(Q.obs-Q.theory).abs().mean())); print('THEORY DONE')
