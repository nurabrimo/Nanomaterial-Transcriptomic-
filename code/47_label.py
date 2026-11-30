"""Rule-based sample labelling of the GEO corpus (control / exposed, replicate group, matched control), validated against the expert-curated collection."""
import re, sys, numpy as np, pandas as pd
B=sys.argv[1]; S=pd.read_csv(f'{B}/samples.csv.gz',dtype=str).fillna(''); gold=pd.read_csv(f'{B}/gold.csv',dtype=str)
S=S[S.organism.str.contains('Homo sapiens|Mus musculus|Rattus')].drop_duplicates(['gse','gsm'])
S=S[~S.molecule.str.contains('protein|genomic',case=False)]; S=S[(S.strategy=='')|S.strategy.str.contains('RNA-Seq|OTHER',case=False)]; S=S[~S.libsource.str.contains('single cell',case=False)]
NANO=r'nano|\bnps?\b|[a-z0-9]nps?\b|\bmwcnt|\bswcnt|\bcnts?\b|nanotube|graphene|\bgo\b|fullerene|quantum dot|\bqds?\b|\blnps?\b|liposom|micelle|dendrimer|tio2|zno\b|sio2|ceo2|cuo\b|fe3o4|fe2o3|\bspion|\bplga\b|silica|carbon black|polystyrene|plastic'
CTRL=r'\bcontrols?\b|\bctrl\b|\bctl\b|\bcon\b|untreated|un-treated|non-?treated|unexposed|non-?exposed|\bvehicle\b|\bmock\b|\bpbs\b|\bsaline\b|\bnone\b|\bno treatment\b|\bmedium\b|\bmedia\b|\bdmso\b|\bblank\b|\bnaive\b|\bsham\b|(?<![\d.])0 ?(ug|µg|μg|mg|ng|nm|ppm)|\bnt\b'
DROP=re.compile(r'\b(replicate|rep|individual|donor|animal|sample|subject|patient|mouse|batch|array|slide|well|pool|age|sex|gender|id|barcode|lane|date|bmi|weight|tag|hybridi[sz]ation|rin)\b',re.I)
norm=lambda s: re.sub(r'\s+',' ',re.sub(r'[_\-\.,;:/\(\)\[\]|]+',' ',s.lower())).strip()
def title_key(t):
    t=norm(t); t=re.sub(r'\b(biological|technical|bio|tech)\b','',t); t=re.sub(r'\b(replicate|replicates|rep|repeat|sample|donor|mouse|animal|r|n|s|#)\s*\d+[a-z]?\b',' ',t); t=re.sub(r'\b(rep|r|n|s|m)\d+\b',' ',t); t=re.sub(r'\[.*?\]',' ',t)
    t=re.sub(r'[\s]+(\d{1,2}|[a-f])$','',t.strip()); t=re.sub(r'(?<=[a-z])\d{1,2}$','',t) if re.search(r'[a-z]{3,}\d{1,2}$',t) else t
    return re.sub(r'\s+',' ',t).strip()
def char_key(c): return norm(' | '.join(p for p in c.split(' | ') if not DROP.search(p.split(':')[0])))
def quality(k):
    v=k.value_counts(); return (v[v>=2].sum()/len(k))*(1 if 2<=len(v)<=0.5*len(k)+1 else 0), (v>=2).sum()
out=[]
for g,d in S.groupby('gse'):
    d=d.copy()
    if len(d)<6: continue
    cand={'chars':d.chars.map(char_key)+' ~ '+d.source.map(norm),'title':d.title.map(title_key)}
    cand['both']=cand['title']+' ~ '+cand['chars']
    best=max(cand,key=lambda k:(round(quality(cand[k])[0],1),quality(cand[k])[1]))
    if quality(cand[best])[0]<0.5: continue
    d['group']=cand[best].values; d['how']=best; txt=(d.title+' | '+d.source+' | '+d.chars).map(norm); tr=d.chars.map(lambda c:norm(' | '.join(p.split(':',1)[-1] for p in c.split(' | ') if re.search(r'treat|agent|expos|compound|stimul|condition|dose|group|material|particle|drug',p.split(':')[0],re.I))))
    ti=d.title.map(norm); ctr=tr.where(tr!='',ti)
    isc=ctr.str.contains(CTRL,regex=True)|(ti.str.contains(CTRL,regex=True)&~ti.str.contains(NANO,regex=True))
    isn=(ctr+' '+ti).str.contains(NANO,regex=True)
    d['is_ctrl']=(isc&~(tr.str.contains(NANO,regex=True)&~tr.str.contains(r'\bno |without|free|control|0 ?(?:ug|mg)',regex=True))).values; d['is_nano']=(isn&~d.is_ctrl).values; d['txt']=txt.values
    gr=d.groupby('group').agg(n=('gsm','size'),c=('is_ctrl','mean'),na=('is_nano','mean'),txt=('txt','first'))
    gr=gr[gr.n>=2]; C=gr[gr.c>0.6]; N=gr[(gr.na>0.6)&(gr.c<0.4)]
    if C.empty or N.empty: continue
    tok=lambda s:set(re.sub(CTRL,' ',re.sub(NANO,' ',s)).split()); CT={k:tok(v) for k,v in C.txt.items()}; mc={}
    for k,v in N.txt.items():
        a=tok(v); mc[k]=max(CT,key=lambda q:len(a&CT[q])/max(1,len(a|CT[q])))
    d['matched_ctrl']=d.group.map(mc).fillna(''); d['role']=np.where(d.group.isin(C.index),'control',np.where(d.group.isin(N.index),'nano','other')); out.append(d)
L=pd.concat(out); L.to_csv(f'{B}/labels.csv.gz',index=False)
print('labelled series',L.gse.nunique(),'samples',len(L),L.role.value_counts().to_dict())
m=L.merge(gold,on='gsm',how='inner',suffixes=('','_g')); print('\nVALIDATION vs curated atlas: samples',len(m),'series',m.gse.nunique(),'of',gold.gse.nunique(),'curated series')
t=m[m.role!='other']; gc=t.gold_ctrl=='1'; pc=t.role=='control'
print('control label: precision %.3f recall %.3f accuracy %.3f'%((gc&pc).sum()/pc.sum(),(gc&pc).sum()/gc.sum(),(gc==pc).mean()),'| coverage (not "other") %.2f'%(len(t)/len(m)))
from sklearn.metrics import adjusted_rand_score as ari
q=pd.Series({g:ari(x.gold_group,x.group) for g,x in m.groupby('gse') if len(x)>5}); print('grouping ARI per series: median %.2f, >=0.9 in %d/%d, <0.5 in %d'%(q.median(),(q>=.9).sum(),len(q),(q<.5).sum()))
acc=pd.Series({g:((x.gold_ctrl=='1')==(x.role=='control')).mean() for g,x in t.groupby('gse')}); print('per-series control accuracy: perfect in %d/%d'%((acc==1).sum(),len(acc))); print('worst:',acc.nsmallest(8).round(2).to_dict())
P=L.groupby('gse').agg(nano=('group',lambda x:x[L.loc[x.index,'role']=='nano'].nunique()),n=('gsm','size'),strat=('strategy','first'),org=('organism','first'))
print('\nseries with >=2 nano groups:',(P.nano>=2).sum()); new=P[~P.index.isin(gold.gse)]; print('NEW series (not in curated atlas):',len(new),'samples',new.n.sum(),'| by type',new.strat.replace('','array').value_counts().to_dict())
nc=L[L.role=='control'].groupby(['gse','group']).size(); print('matched-control group size distribution:',nc.clip(upper=10).value_counts().sort_index().to_dict())
