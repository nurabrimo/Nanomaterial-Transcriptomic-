import os, re, numpy as np, pandas as pd
os.chdir(os.path.expandvars('$NANO_ROOT'))
a=pd.read_csv('data/extraction_A.csv',dtype=str); b=pd.read_csv('data/extraction_B.csv',dtype=str); old=pd.read_csv('data/direct_measurements.csv',dtype=str)
a=a[~((a.pmid=='36198715')&(a.measure=='other'))]           # deformation rows duplicate the modulus rows
num=lambda s: ','.join(re.findall(r'\d+\.?\d*',str(s))) if isinstance(s,str) else ''
f1=lambda s: (re.findall(r'\d+\.?\d*',str(s)) or [''])[0]
def fam(s):
    s=str(s).lower()
    for k in ['dextrin','dex','chitosan','citrate','750','5000','sh','ctab','peg','boron','sib','hap','hydroxy','bn','graphene','mwcnt','nanotube','fe2','iron','tio','titan','silver','ag','silica','si']:
        if k in s: return {'dex':'dex10','hydroxy':'hap','iron':'fe2','titan':'tio','nanotube':'mwcnt','ag':'silver','sib':'boron'}.get(k,k)
    return s[:6]
for d in (a,b):
    d['k']=d.pmid+'|'+(d.material.fillna('')+' '+d.coating.fillna('')).map(fam)+'|'+d.cell_type.fillna('').str.upper().str.replace(r'[^A-Z0-9]','',regex=True).str[:6]+'|'+d.time_h.map(f1)+'|'+d.dose_value.map(f1)+'|'+d.dose_unit.fillna('').str[:2]+'|'+d.region.fillna('')+'|'+d.serum_in_exposure.fillna('')*(d.pmid=='36198715')+'|'+d.measure.fillna('')
m=a.drop_duplicates('k').merge(b.drop_duplicates('k'),on='k',suffixes=('_a','_b'))
print('rows A',len(a),'B',len(b),'| automatically matched',len(m))
x,y=m.direction_a,m.direction_b; po=(x==y).mean(); c=['softer','stiffer','no_change']; pe=sum((x==k).mean()*(y==k).mean() for k in c); print('direction agreement %.2f, kappa %.2f'%(po,(po-pe)/(1-pe))); print(m[x!=y][['k','direction_a','direction_b']].to_string())
print('matched per paper',m.k.str.split('|').str[0].value_counts().to_dict())
print('\nDirections per paper (A | B) vs my abstract-only code')
for p in sorted(a.pmid.unique()):
    o=old[old.pmid==p]; print(p,o.first_author.iloc[0].ljust(14),a[a.pmid==p].direction.value_counts().to_dict(),'|',b[b.pmid==p].direction.value_counts().to_dict(),'| abstract code:',o.direction.iloc[0])
os.makedirs('results4',exist_ok=True); m.to_csv('results4/coder_matched.csv',index=False)
