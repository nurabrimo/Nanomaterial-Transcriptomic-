"""Census of all nanomaterial expression series in GEO (human, mouse, rat): metadata, and availability of NCBI-generated uniform RNA-seq counts."""
import urllib.request, urllib.parse, json, time, os, re, pandas as pd
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.expandvars('$NANO_ROOT')); os.makedirs('data/geo_big',exist_ok=True)
def get(u,n=5,raw=False):
    for i in range(n):
        try:
            d=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'geo-census/1.0'}),timeout=90).read(); return d if raw else json.loads(d)
        except Exception as e: err=e; time.sleep(2*(i+1))
    return None
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
nano='(nanoparticle*[All Fields] OR nanomaterial*[All Fields] OR nanotube*[All Fields] OR "graphene oxide"[All Fields] OR nanosilver[All Fields] OR nanoplastic*[All Fields])'
ids={}
for org in ['Homo sapiens','Mus musculus','Rattus norvegicus']:
    for ty in ['expression profiling by high throughput sequencing','expression profiling by array']:
        r=get(E+'esearch.fcgi?'+urllib.parse.urlencode(dict(db='gds',term=f'{nano} AND "{org}"[Organism] AND "{ty}"[DataSet Type] AND gse[Entry Type]',retmode='json',retmax=5000)))
        for i in r['esearchresult']['idlist']: ids.setdefault(i,set()).add((org,'RNA-seq' if 'sequencing' in ty else 'array'))
        time.sleep(.5)
L=list(ids); rows=[]
for k in range(0,len(L),100):
    r=get(E+'esummary.fcgi?'+urllib.parse.urlencode(dict(db='gds',id=','.join(L[k:k+100]),retmode='json')))
    for i in r['result']['uids']:
        a=r['result'][i]; rows.append(dict(gse=a['accession'],title=a['title'],summary=a['summary'],n=int(a['n_samples']),taxon=a['taxon'],gpl=a['gpl'],date=a['pdat'],pmids=';'.join(map(str,a.get('pubmedids',[]))),tech=';'.join(sorted({t for _,t in ids[i]})),samples=' || '.join(x['title'] for x in a.get('samples',[]))))
    time.sleep(.5)
D=pd.DataFrame(rows).drop_duplicates('gse')
def counts(g):
    d=get(f'https://www.ncbi.nlm.nih.gov/geo/download/?acc={g}',n=3,raw=True)
    if d is None: return g,None
    return g,';'.join(sorted(set(re.findall(r'file=([A-Za-z0-9_.\-]*raw_counts[A-Za-z0-9_.\-]*\.tsv\.gz)',d.decode('utf8','replace')))))
R=D[D.tech.str.contains('RNA')].gse.tolist()
with ThreadPoolExecutor(3) as ex: C=dict(ex.map(counts,R))
D['ncbi_counts']=D.gse.map(C); D.to_csv('data/geo_big/census.csv',index=False)
print('unique series',len(D),'samples',D.n.sum()); print(D.groupby('tech').agg(series=('gse','size'),samples=('n','sum')))
q=D[D.tech.str.contains('RNA')]; print('RNA-seq series: lookup failed',q.ncbi_counts.isna().sum(),'| with NCBI counts',(q.ncbi_counts.fillna('')!='').sum(),'samples',q[q.ncbi_counts.fillna('')!=''].n.sum())
print(q[q.ncbi_counts.fillna('')!=''].groupby('taxon').agg(series=('gse','size'),samples=('n','sum')))
old={x.split('_')[0] for x in pd.read_csv('results/contrast_info.csv').dataset}; print('overlap with curated atlas',len(old&set(D.gse)),'of',len(old))
