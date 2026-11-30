"""Gene-symbol level matrices and gene-set scores for every contrast."""
import pickle, glob, os, re, numpy as np, pandas as pd
W = os.path.expandvars('$NANO_ROOT'); os.chdir(W)
hs = pd.read_csv('data/biomart/human.tsv', sep='\t').dropna(subset=['Gene name'])
h2s = dict(zip(hs['Gene stable ID'], hs['Gene name']))
def ortho(f):
    d = pd.read_csv(f, sep='\t').dropna(subset=['Human gene name'])
    d = d[d['Human homology type'] == 'ortholog_one2one']
    return dict(zip(d['Gene stable ID'], d['Human gene name']))
maps = {'ENSG': h2s, 'ENSMUSG': ortho('data/biomart/mmusculus.tsv'), 'ENSRNOG': ortho('data/biomart/rnorvegicus.tsv')}
def to_symbol(df):
    df = df.copy(); df.index = df.index.astype(str).str.replace(r'\.\d+$', '', regex=True)
    df = df[~df.index.duplicated()]
    pre = max(['ENSMUSG', 'ENSRNOG', 'ENSG'], key=lambda p: sum(str(i).startswith(p) for i in df.index))
    m = maps[pre]
    df = df[df.index.isin(m.keys())]
    df = df.groupby(df.index.map(m)).mean()
    return df
T, L, info = [], [], []
for f in sorted(glob.glob('results/contrasts/*.pkl')):
    r = pickle.load(open(f, 'rb'))
    T.append(to_symbol(r['t'])); L.append(to_symbol(r['logFC'])); info.append(r['info'])
T = pd.concat(T, axis=1); L = pd.concat(L, axis=1); info = pd.concat(info, ignore_index=True).set_index('key')
T = T[info.index]; L = L[info.index]
keep = T.notna().sum(1) >= 0.25 * T.shape[1]
T, L = T[keep], L[keep]
print('gene matrix', T.shape, 'median genes per contrast', int(T.notna().sum().median()))
T.to_pickle('results/T_symbol.pkl'); L.to_pickle('results/L_symbol.pkl')

def gmt(f):
    return {l.split('\t')[0]: l.rstrip('\n').split('\t')[2:] for l in open(f)}
H = gmt('data/genesets/h.all.gmt'); C6 = gmt('data/genesets/c6.all.gmt'); BP = gmt('data/genesets/c5.go.bp.gmt'); CC = gmt('data/genesets/c5.go.cc.gmt'); RE = gmt('data/genesets/c2.cp.reactome.gmt')
sets = {'MECH5 (Urbanska 2025)': ['CAV1', 'FHL2', 'IGFBP7', 'TAGLN', 'THBS1'],
        'YAP/TAZ targets (Wang 2018)': ['MYOF', 'AMOTL2', 'LATS2', 'CCN2', 'CCN1', 'ANKRD1', 'ASAP1', 'AXL', 'F3', 'IGFBP3', 'CRIM1', 'FJX1', 'FOXF2', 'GADD45B', 'CCDC80', 'NT5E', 'DOCK5', 'PTPN14', 'ARHGEF17', 'NUAK2', 'TGFB2', 'RBMS3']}
want = {'CORDENONSI_YAP_CONSERVED_SIGNATURE': C6, 'GOBP_STRESS_FIBER_ASSEMBLY': BP, 'GOCC_CELL_SUBSTRATE_JUNCTION': CC, 'GOBP_FOCAL_ADHESION_ASSEMBLY': BP, 'GOCC_ACTIN_FILAMENT_BUNDLE': CC, 'GOCC_CAVEOLA': CC, 'GOCC_CORTICAL_ACTIN_CYTOSKELETON': CC, 'GOCC_NUCLEAR_LAMINA': CC,
        'GOBP_ACTOMYOSIN_STRUCTURE_ORGANIZATION': BP, 'GOBP_INTERMEDIATE_FILAMENT_ORGANIZATION': BP, 'GOBP_CELL_SUBSTRATE_ADHESION': BP,
        'GOBP_RESPONSE_TO_MECHANICAL_STIMULUS': BP, 'GOBP_MICROTUBULE_CYTOSKELETON_ORGANIZATION': BP,
        'REACTOME_RHO_GTPASES_ACTIVATE_ROCKS': RE, 'REACTOME_SMOOTH_MUSCLE_CONTRACTION': RE, 'REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS': RE, 'REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION': RE}
for k, lib in want.items():
    if k in lib: sets[k] = lib[k]
    else: print('MISSING set', k)
sets.update(H)
pickle.dump(sets, open('results/genesets_used.pkl', 'wb'))
mu, sd = T.mean(), T.std()
rows = {}
for name, genes in sets.items():
    g = [x for x in dict.fromkeys(genes) if x in T.index]
    sub = T.loc[g]
    k = sub.notna().sum()
    z = (sub.mean() - mu) / (sd / np.sqrt(k))
    z[k < max(3, 0.5 * len(g))] = np.nan
    rows[name] = z
S = pd.DataFrame(rows)
S.to_csv('results/set_scores_z.csv')
Lm = pd.DataFrame({n: L.reindex([x for x in dict.fromkeys(g) if x in L.index]).mean() for n, g in sets.items()})
Lm.to_csv('results/set_scores_logfc.csv')
info.to_csv('results/contrast_info.csv')
mg = sets['MECH5 (Urbanska 2025)']
print('MECH5 coverage per contrast:', T.loc[mg].notna().sum().value_counts().to_dict())
print('MECH5 z: n', S.iloc[:, 0].notna().sum(), 'mean', round(S.iloc[:, 0].mean(), 3), 'median', round(S.iloc[:, 0].median(), 3), 'frac>0', round((S.iloc[:, 0] > 0).mean(), 3))
print(T.loc[mg].median(1).round(2).to_dict())
