"""Enlarged corona compendium: four public data sets (human serum, bovine serum, mouse lung lavage fluid, mouse plasma library)."""
import os, re, json, numpy as np, pandas as pd, scipy.stats as ss
W = os.path.expandvars('$NANO_ROOT'); os.chdir(W)
CL = {'Albumin': r'^ALB$', 'Apolipoproteins': r'^APO', 'Complement': r'^(C1Q[ABC]|C1R[AB]?|C1S[AB12]?|C[2-9]|C4[AB]|C4BP[AB]?|C8[ABG]|CF[BDHIP]|CFHR\d|HC)$', 'Coagulation': r'^(F2|F5|F7|F9|F10|F11|F12|F13A1|F13B|FGA|FGB|FGG|KNG1|KNG2|PLG|SERPINC1|KLKB1|PROC|PROS1|HRG)$',
      'Adhesive glycoproteins': r'^(FN1|VTN|THBS1|THBS4|VWF|TNC|SPP1|ECM1|LUM|FBLN1|TGFBI|POSTN|NID1|HSPG2)$'}
def shares(M):      # M: genes x samples intensities
    M = M.copy(); M.index = M.index.astype(str).str.upper(); M = M.groupby(level=0).sum(); fr = M / M.sum(); out = pd.DataFrame({k: fr[[bool(re.match(v, g)) for g in fr.index]].sum() for k, v in CL.items()}); out['n_proteins'] = (M > 0).sum(); return out
rows = []
old = pd.read_csv('results2/table_corona_classes.csv')
for _, r in old.iterrows(): rows.append(dict(study=r.study, fluid='human serum' if r.study == 'PXD050007' else 'bovine serum', condition=r.condition, is_ref=bool(r.is_ref), n_rep=np.nan, **{k: r[k] for k in CL}))
# mouse plasma library
d = pd.read_csv('data/pride/PXD074118/all_materials_proteomics.csv'); names = d.iloc[0, 1:].astype(str).values; M = d.iloc[1:, 1:].apply(pd.to_numeric, errors='coerce').fillna(0); M.index = d.iloc[1:, 0].astype(str).values; M.columns = names
S = shares(M); S['material'] = [re.sub(r'\.\d+$', '', n) for n in S.index]; lib = S.groupby('material')[list(CL)].mean(); nrep = S.groupby('material').size()
print('library materials:', len(lib), '| names:', list(lib.index)[:60])
isref = lib.index.str.lower().str.contains('plasma|serum|control|blank|neat')
for m_, r in lib.iterrows(): rows.append(dict(study='PXD074118', fluid='mouse plasma', condition=m_, is_ref=bool(re.search('plasma|serum|control|blank|neat', m_.lower())), n_rep=int(nrep[m_]), **{k: r[k] for k in CL}))
# mouse lung lavage fluid, TiO2 (P25)
p = pd.read_csv('data/pride/PXD041036/proteinGroups.txt', sep='\t', low_memory=False); p = p[(p.get('Reverse') != '+') & (p.get('Only identified by site') != '+')]; p['gene'] = p['Fasta headers'].astype(str).str.extract(r'GN=([A-Za-z0-9\-]+)')[0]; p = p.dropna(subset=['gene'])
Mi = p[[c for c in p.columns if c.startswith('Intensity ') ]].astype(float); Mi.index = p.gene.values; Sl = shares(Mi); Sl['grp'] = ['lavage fluid' if 'BALF' in c else 'TiO2 (P25)' for c in Sl.index]
for g_, r in Sl.groupby('grp')[list(CL)].mean().iterrows(): rows.append(dict(study='PXD041036', fluid='mouse lung lavage fluid', condition=g_, is_ref=(g_ == 'lavage fluid'), n_rep=3, **{k: r[k] for k in CL}))
A = pd.DataFrame(rows); A = A[~A.condition.astype(str).str.startswith('SPQC')]; A.to_csv('results3/table_corona_all.csv', index=False)
R = dict(n_studies=int(A.study.nunique()), n_coronas=int((~A.is_ref).sum()), by_study={s: int((~g.is_ref).sum()) for s, g in A.groupby('study')}, refs={s: g[g.is_ref].condition.tolist() for s, g in A.groupby('study')})
enr = []
for s, g in A.groupby('study'):
    ref = g[g.is_ref]
    if ref.empty: continue
    ref = ref[list(CL)].mean()
    for _, r in g[~g.is_ref].iterrows(): enr.append(dict(study=s, fluid=r.fluid, condition=r.condition, **{k: r[k] / ref[k] if ref[k] > 0 else np.nan for k in CL}))
EN = pd.DataFrame(enr); EN.to_csv('results3/table_corona_enrichment_all.csv', index=False)
R['with_reference'] = dict(n=int(len(EN)), studies=int(EN.study.nunique()), albumin_depleted=int((EN.Albumin < 1).sum()), **{k.replace(' ', '_') + '_median_fold': float(EN[k].median()) for k in CL}, **{k.replace(' ', '_') + '_n_enriched': int((EN[k] > 1).sum()) for k in CL}, adhesive_min=float(EN['Adhesive glycoproteins'].min()), adhesive_max=float(EN['Adhesive glycoproteins'].max()))
L = A[(A.study == 'PXD074118') & ~A.is_ref]
R['library'] = dict(n_materials=int(len(L)), albumin_range=[float(L.Albumin.min()), float(L.Albumin.max())], albumin_median=float(L.Albumin.median()), adhesive_range=[float(L['Adhesive glycoproteins'].min()), float(L['Adhesive glycoproteins'].max())], adhesive_median=float(L['Adhesive glycoproteins'].median()),
                    adhesive_fold_range=float(L['Adhesive glycoproteins'].max() / max(L['Adhesive glycoproteins'].min(), 1e-9)), apo_range=[float(L.Apolipoproteins.min()), float(L.Apolipoproteins.max())], complement_range=[float(L.Complement.min()), float(L.Complement.max())],
                    top_adhesive=L.sort_values('Adhesive glycoproteins', ascending=False).condition.head(5).tolist(), low_adhesive=L.sort_values('Adhesive glycoproteins').condition.head(5).tolist())
R['lung'] = {r.condition: {k: float(r[k]) for k in CL} for _, r in A[A.study == 'PXD041036'].iterrows()}
json.dump(R, open('results3/corona_stats.json', 'w'), indent=1, default=float)
for k, v in R.items(): print(k, json.dumps(v, default=float)[:700])
