"""Annotate every contrast: material class, geometry, size, coating, protein in dispersion medium, biological system."""
import re, os, numpy as np, pandas as pd
W = os.path.expandvars('$NANO_ROOT'); os.chdir(W)
I = pd.read_csv('results/contrast_info.csv', index_col=0)
D = pd.read_excel('data/Data_characteristics.xlsx', sheet_name='Data info').set_index('ID')
M = pd.read_excel('data/Data_characteristics.xlsx', sheet_name='Material characteristics'); M.columns = [c.strip() for c in M.columns]
I['system'] = I.dataset.map(D['type']); I['biosystem'] = I.dataset.map(D['biological_system']); I['technology'] = I.dataset.map(D['technology'])
I['citation'] = I.dataset.map(D['citation']); I['doi'] = I.dataset.map(D['doi'])

def klass(t):
    s = t.lower().strip()
    if re.search(r'agno3|ag_ions|ag2co3|cocl2', s): return 'ionic control', 'none', 'comparator'
    if re.search(r'^lps$|^aav$|di-2|di-basc|fura|^gsno$', s): return 'non-particle control', 'none', 'comparator'
    if re.search(r'asbestos|crocidolite', s): return 'asbestos', 'fibre', 'comparator'
    if 'glass wool' in s: return 'glass wool', 'fibre', 'comparator'
    if re.search(r'chapel_hill|^ufp$|sanding dust', s): return 'ambient/process dust', 'particle', 'comparator'
    if re.search(r'swcnt|mwcnt|cnt|carbon_nanotubes|carbon nanotubes', s): return 'carbon nanotubes', 'fibre', 'ENM'
    if 'graphite nanofibers' in s or s == 'graphite': return 'graphite fibres', 'fibre', 'ENM'
    if re.search(r'carbon black', s): return 'carbon black', 'particle', 'ENM'
    if 'fullerene' in s: return 'fullerene', 'particle', 'ENM'
    if re.search(r'^go$|^gonh2$', s): return 'graphene oxide', 'sheet', 'ENM'
    if 'graphene quantum' in s: return 'graphene quantum dots', 'particle', 'ENM'
    if 'fe3o4_tio2' in s: return 'Fe3O4@TiO2', 'particle', 'ENM'
    if 'nanobelt' in s: return 'TiO2', 'fibre', 'ENM'
    if 'tio2 nanotubes' in s: return 'TiO2 nanotube surface', 'surface', 'comparator'
    if 'tio2' in s: return 'TiO2', 'particle', 'ENM'
    if re.search(r'sio2|silica', s): return 'SiO2', 'particle', 'ENM'
    if 'ag2s' in s: return 'Ag2S', 'particle', 'ENM'
    if re.search(r'agnp|nanoag|^ag\d|_agnps', s): return 'Ag', 'particle', 'ENM'
    if re.search(r'^au', s): return 'Au', 'particle', 'ENM'
    if 'zno' in s: return 'ZnO', 'particle', 'ENM'
    if 'cuo' in s: return 'CuO', 'particle', 'ENM'
    if 'ceo2' in s: return 'CeO2', 'particle', 'ENM'
    if 'spio' in s: return 'iron oxide', 'particle', 'ENM'
    if re.search(r'plga|eudragit|^ps$', s): return 'polymer', 'particle', 'ENM'
    if 'hydroxyapatite' in s: return 'hydroxyapatite', 'particle', 'ENM'
    if re.search(r'^wc', s): return 'tungsten carbide', 'particle', 'ENM'
    return 'UNCLASSIFIED', 'NA', 'NA'
k = I.treatment.map(klass)
I['mat_class'] = [x[0] for x in k]; I['geometry'] = [x[1] for x in k]; I['role'] = [x[2] for x in k]
I['cotreatment'] = I.treatment.str.contains(r'_IL13|_LPS|_OVA|HDM2|GSNO-loaded', regex=True)
# micron-scale crystalline silica used as positive control in some in vivo studies
I.loc[(I.mat_class == 'SiO2') & I.dataset.isin(['GSE29110', 'GSE30178', 'GSE30180', 'GSE30213', 'GSE30214', 'GSE30215', 'GSE62769']), 'role'] = 'comparator'
I.loc[(I.mat_class == 'SiO2') & (I.role == 'comparator'), 'mat_class'] = 'micron silica'

# time in hours
u = I.time_point_unit.fillna('').str.lower(); tp = pd.to_numeric(I.time_point, errors='coerce')
f = np.where(u.str.startswith('h'), 1, np.where(u.str.startswith('d'), 24, np.where(u.str.startswith('week'), 168, np.where(u == 'mo', 730, np.nan))))
I['time_h'] = tp * f
I['dose_num'] = pd.to_numeric(I.dose, errors='coerce')
I['dose_rank'] = I.groupby(['dataset', 'treatment'])['dose_num'].transform(lambda x: (x.rank(method='dense') - 1) / max(x.nunique() - 1, 1) if x.notna().any() else np.nan)
I.loc[I.groupby(['dataset', 'treatment'])['dose_num'].transform('nunique') <= 1, 'dose_rank'] = np.nan

lin = {'epithelial': 'A549|BEAS|16lu|SAE|bronchial|Caco|HT29|HepG2|HepaRG|HaCaT|MCF-7|HeLa|HET1A|HMEC|FE1',
       'myeloid': 'THP-1|RAW264|BMM|HMDM|MDDC|SIM-A9', 'lymphoid/blood': 'Jurkat|PBMC|CD34',
       'endothelial': 'HUVEC|HPAEC|PAEC|HAEC|EA.hy926', 'mesenchymal/stem': 'MRC9|mESC|HBMSC|Muscle stem|hONS', 'neural': 'N24|Y79|Spinal'}
def lineage(r):
    if r.system != 'In vitro': return 'tissue: ' + str(r.biosystem).split(',')[0].strip().lower()
    for kx, pat in lin.items():
        if re.search(pat, str(r.biosystem), re.I): return kx
    return 'other'
I['lineage'] = I.apply(lineage, axis=1)

# material characteristics join (dataset + treatment name)
def norm(s): return re.sub(r'[^a-z0-9]', '', str(s).lower().replace('‐', '-'))
def first_num(s):
    s = str(s).replace('−', '-').replace('–', '-').replace(',', '')
    m = re.findall(r'(?<![a-zA-Z])[-+]?\s*\d+\.?\d*', s)
    if not m: return np.nan
    v = [float(x.replace(' ', '')) for x in m[:2]]
    if re.search(r'\d\s*-\s*\d', s) and len(v) == 2 and '±' not in s: return (abs(v[0]) + abs(v[1])) / 2
    return v[0]
rows = []
for _, r in M.iterrows():
    for ds in [x.strip() for x in str(r['Data set ID']).split(',')]:
        rows.append(dict(dataset=ds, tnorm=norm(r['Mapping to treatment']), size_nm=first_num(r['TEM diameter (nm)']) if not np.isnan(first_num(r['TEM diameter (nm)'])) else first_num(r['Nominal Diameter (nm)']),
                         zeta_water=first_num(r['Zeta potential (water) (mV)']), zeta_medium=first_num(r['Zeta potential (medium) (mV)']), bet=first_num(r['BET surafce area (m2/g)']),
                         coating=str(r['Coating']), dispersant=str(r['Dispersant']), shape=str(r['Shape description'])))
MM = pd.DataFrame(rows)
# dataset ids in the material table are GEO series; atlas ids may carry suffixes (e.g. GSE84982_Caco2)
def find(r):
    base = r.dataset
    cand = MM[MM.dataset.map(lambda d: d == base or base.startswith(d.replace('…', '')) or d.startswith(base.split('_')[0]))]
    if cand.empty: return pd.Series(dtype=object)
    t = norm(r.treatment)
    c2 = cand[cand.tnorm == t]
    if c2.empty: c2 = cand[cand.tnorm.map(lambda x: len(x) > 2 and (t.startswith(x) or x.startswith(t)))]
    if c2.empty and cand.tnorm.nunique() == 1: c2 = cand
    if c2.empty: return pd.Series(dtype=object)
    return c2.iloc[0][['size_nm', 'zeta_water', 'zeta_medium', 'bet', 'coating', 'dispersant', 'shape']]
J = I.apply(find, axis=1)
I = pd.concat([I, J], axis=1)
I.loc[I.size_nm > 5000, 'size_nm'] = np.nan
cz = I.coating.fillna('nan').str.lower()
I['coated'] = np.where(cz.isin(['nan', '']), np.nan, (~cz.isin(['none', 'uncoated', 'uncapped', 'unknown'])).astype(float))
dz = I.dispersant.fillna('nan').str.lower()
prot = dz.str.contains(r'serum|fbs|bsa|bal|albumin|complete hepatocyte|fcs')
I['protein_medium'] = np.where(dz.isin(['nan', 'np', 'not provided', 'not given', '-']), np.nan, prot.astype(float))
I.loc[dz.str.contains('serum-free'), 'protein_medium'] = 0
I.to_csv('results/atlas_annot.csv')
print(I.role.value_counts().to_dict(), '| cotreatment', int(I.cotreatment.sum()))
print(I[I.mat_class == 'UNCLASSIFIED'].treatment.unique())
e = I[(I.role == 'ENM') & ~I.cotreatment]
print('ENM contrasts', len(e), 'datasets', e.dataset.nunique())
print(e.groupby('mat_class').agg(n=('dataset', 'size'), ds=('dataset', 'nunique')).sort_values('n', ascending=False).T.to_string())
print(e.groupby(['system', 'geometry']).size().to_dict())
print(e.lineage.value_counts().to_dict())
print('annot coverage:', {c: int(e[c].notna().sum()) for c in ['size_nm', 'zeta_water', 'zeta_medium', 'bet', 'coated', 'protein_medium', 'time_h', 'dose_rank']})
print(e.groupby('protein_medium').agg(n=('dataset', 'size'), ds=('dataset', 'nunique')).to_string())
