"""On DCC: for every census series fetch GEO series-matrix file(s): full file for arrays, header for all. Writes one sample-metadata table."""
import os, re, gzip, io, sys, time, urllib.request, pandas as pd
from concurrent.futures import ThreadPoolExecutor
B='/path/to/nanoatlas'; D=pd.read_csv(f'{B}/census.csv'); os.makedirs(f'{B}/matrix',exist_ok=True)
def get(u,n=5):
    for i in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'geo-census/1.0'}),timeout=300).read()
        except Exception as e:
            if '404' in str(e): return None
            time.sleep(3*(i+1))
    return None
def one(g):
    base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/'; h=get(base)
    if h is None: return g,[],'no_listing'
    fs=sorted(set(re.findall(r'href="([^"]+series_matrix\.txt\.gz)"',h.decode('utf8','replace')))); rows=[]
    for f in fs:
        p=f'{B}/matrix/{f}'
        if not os.path.exists(p):
            d=get(base+f)
            if d is None: return g,rows,'download_failed'
            open(p+'.part','wb').write(d); os.replace(p+'.part',p)
        S={}; table=0
        with gzip.open(p,'rt',errors='replace') as fh:
            for line in fh:
                if line.startswith('!Sample_'):
                    k,*v=line.rstrip('\n').split('\t'); v=[x.strip('"') for x in v]; S.setdefault(k[8:],[]).append(v)
                elif line.startswith('!series_matrix_table_begin'):
                    next(fh,None); table=sum(1 for _ in range(50) if not (next(fh,'!').startswith('!'))); break
        if 'geo_accession' not in S: continue
        n=len(S['geo_accession'][0])
        j=lambda k,i:' | '.join(v[i] for v in S.get(k,[]) if i<len(v) and v[i])
        for i in range(n): rows.append(dict(gse=g,file=f,gsm=S['geo_accession'][0][i],title=j('title',i),source=j('source_name_ch1',i),chars=j('characteristics_ch1',i),source2=j('source_name_ch2',i),chars2=j('characteristics_ch2',i),treat=j('treatment_protocol_ch1',i)[:1500],organism=j('organism_ch1',i),gpl=j('platform_id',i),molecule=j('molecule_ch1',i),strategy=j('library_strategy',i),libsource=j('library_source',i),has_table=table>5))
    return g,rows,'ok' if rows else 'empty'
allr=[]; st={}
with ThreadPoolExecutor(6) as ex:
    for k,(g,r,s) in enumerate(ex.map(one,D.gse)):
        allr+=r; st[g]=s
        if k%50==0: print(k,g,s,len(allr),flush=True)
M=pd.DataFrame(allr); M.to_csv(f'{B}/samples.csv.gz',index=False); pd.Series(st).to_csv(f'{B}/fetch_status.csv')
print('DONE samples',len(M),'series',M.gse.nunique(),'| status',pd.Series(st).value_counts().to_dict()); print(M.strategy.value_counts().head(12)); print('with expression table:',M[M.has_table].gse.nunique(),'series',M.has_table.sum(),'samples')
