"""Overlap- and noise-corrected similarity using all controls.
num = cov(A-C,B-C) - s2C/nc ; dA = var(A-C) - s2A/nA - s2C/nc ; r = num/sqrt(dA*dB).
Stage 1: planted effects in real control samples. The reliability threshold is chosen on one half of the series and evaluated on the other half.
Stage 2 (after stage 1 is saved): the same 585 pairs as 48_corpus_leak.py (same code and seed), with the corrected value added. Control-only check included."""
import json, zlib
B0='/path/to/nanoatlas'; full=open(f'{B0}/code/48_corpus_leak.py').read(); pre,rest=full.split("pair=[];null=[];stat={}"); exec(pre)
os.makedirs(f'{B0}/out2',exist_ok=True)
def s2(X): Z=X-X.mean(0,keepdims=True); return Z.var(axis=1,ddof=1).mean()
def corr(XA,XB,XC):
    c=XC.mean(1); a=XA.mean(1)-c; b=XB.mean(1)-c; a=a-a.mean(); b=b-b.mean(); sc=s2(XC)/XC.shape[1]
    num=(a*b).mean()-sc; va,vb=(a*a).mean(),(b*b).mean(); dA=va-s2(XA)/XA.shape[1]-sc; dB=vb-s2(XB)/XB.shape[1]-sc
    return dict(conv=(a*b).mean()/np.sqrt(va*vb),half_corr=num/np.sqrt(va*vb),relA=dA/va,relB=dB/vb,corr=num/np.sqrt(dA*dB) if dA>0 and dB>0 else np.nan)
def sep(XA,XB,XC,g,k=10):
    n=XC.shape[1]; h=n//2; o=[]
    for _ in range(k): p=g.permutation(n); o.append((np.corrcoef(XA.mean(1)-XC[:,p[:h]].mean(1),XB.mean(1)-XC[:,p[:h]].mean(1))[0,1],np.corrcoef(XA.mean(1)-XC[:,p[:h]].mean(1),XB.mean(1)-XC[:,p[h:2*h]].mean(1))[0,1]))
    return np.mean(o,0)
# ---------------- stage 1
rows=[]
for g,d in L[L.role=='control'].groupby('gse'):
    big=d.groupby('group').gsm.nunique(); big=big[big>=6]
    if big.empty: continue
    try: X,kind=matrix(g,L[L.gse==g])
    except Exception as e: print('skip',g,type(e).__name__); continue
    if X is None: continue
    X=X.dropna(); X=X.loc[X.std(axis=1)>0]
    if len(X)<4000: continue
    for cg in big.index:
        C=[x for x in d[d.group==cg].gsm.unique() if x in X.columns]; n=len(C)
        if n<6: continue
        V=X[C].values.astype(float); p=len(V); sv=s2(V); rg=np.random.default_rng(zlib.crc32((g+cg).encode()))
        for nt,nc in ((2,2),(2,3),(3,3),(3,4),(3,6)):
            if 2*nt+nc>n: continue
            for snr in (0.,.25,1.,4.):
                for rho in ((0.,) if snr==0 else (0.,.25,.5,.75,1.)):
                    for rep in range(10):
                        q=rg.permutation(n); XA,XB,XC=V[:,q[:nt]],V[:,q[nt:2*nt]],V[:,q[2*nt:2*nt+nc]]
                        # planted sparse effects: 20% of genes; same support; variance = snr * noise variance of one effect
                        z=np.zeros((p,2)); k=rg.random(p)<.2; e=rg.normal(size=(k.sum(),2)); z[k,0]=e[:,0]; z[k,1]=rho*e[:,0]+np.sqrt(1-rho**2)*e[:,1]
                        if snr>0: z=(z-z.mean(0))/z.std(0)*np.sqrt(snr*sv*(1/nt+1/nc))
                        else: z=np.zeros((p,2))  # no planted effect
                        tr=np.corrcoef(z.T)[0,1] if snr>0 else 0.
                        A_,B_=XA+z[:,[0]],XB+z[:,[1]]; r=corr(A_,B_,XC); sh,sp=sep(A_,B_,XC,rg)
                        rows.append(dict(gse=g,kind=kind,nt=nt,nc=nc,snr=snr,rho=rho,truth=tr,shared_half=sh,separate=sp,**r))
    print('stage1',g,len(rows),flush=True)
S1=pd.DataFrame(rows); S1.to_csv(f'{B0}/out2/planted.csv.gz',index=False); sr=sorted(S1.gse.unique()); tune,test=set(sr[::2]),set(sr[1::2])
S1['rel']=S1[['relA','relB']].min(axis=1); rm=lambda q:np.sqrt(((q['corr']-q.truth)**2).mean())
T_=[]; pos=S1[S1.snr>0]
for t in (.1,.2,.3,.4,.5,.6,.7): T_.append(dict(t=t,tune_rmse=rm(pos[pos.gse.isin(tune)&(pos.rel>=t)]),test_rmse=rm(pos[pos.gse.isin(test)&(pos.rel>=t)]),test_kept=(pos[pos.gse.isin(test)].rel>=t).mean(),null_called=(S1[S1.snr==0].rel>=t).mean()))
T_=pd.DataFrame(T_); ok=T_[T_.tune_rmse<=.2]; thr=float(ok.t.min()) if len(ok) else .7
T_.to_csv(f'{B0}/out2/thresholds.csv',index=False); json.dump(dict(threshold=thr,rule='smallest threshold with tuning RMSE <= 0.20',met=bool(len(ok)),tune=sorted(tune),test=sorted(test)),open(f'{B0}/out2/threshold.json','w'))
print(T_.round(3).to_string()); print('THRESHOLD',thr,'criterion met',bool(len(ok)),flush=True)
# ---------------- stage 2: original code and seed; the added calls use no random numbers
rng=np.random.default_rng(7)
a1="pair.append(dict(gse=g,"; assert rest.count(a1)==1; rest=rest.replace(a1,"_M=lambda q:V[:,[col[x] for x in q]].astype(float); _r=corr(_M(G[a]),_M(G[b]),_M(C)); pair.append(dict(cg=cg,fa=a,fb=b,na=len(G[a]),nb=len(G[b]),**_r,gse=g,")
a2="null.append(dict(gse=g,"; assert rest.count(a2)==1
rest=rest.replace(a2,"_c=[x for x in C]; _q=[V[:,[col[x] for x in _c[i*k:(i+1)*k]]].astype(float) for i in range(3)]; _n=corr(*_q) if k>=2 else {}; null.append(dict(**_n,gse=g,").replace("/out/","/out2/")
exec("pair=[];null=[];stat={}"+rest); print('STAGE2 DONE')
