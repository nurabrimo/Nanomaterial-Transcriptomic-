"""General (non-mechanics) analysis of the nanomaterial transcriptome atlas: 50 hallmark programs + a metal-ion response set."""
import os, json, pickle, itertools, numpy as np, pandas as pd, scipy.stats as ss, warnings
warnings.filterwarnings('ignore')
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
W = os.path.expandvars('$NANO_ROOT'); os.chdir(W); os.makedirs('results2', exist_ok=True)
A = pd.read_csv('results/atlas_annot.csv', index_col=0); S = pd.read_csv('results/set_scores_z.csv', index_col=0); T = pd.read_pickle('results/T_symbol.pkl')
gm = lambda f: {l.split('\t')[0]: l.rstrip('\n').split('\t')[2:] for l in open(f)}
BP = gm('data/genesets/c5.go.bp.gmt'); H = gm('data/genesets/h.all.gmt')
metal = sorted(set(BP['GOBP_CELLULAR_RESPONSE_TO_ZINC_ION']) | set(BP['GOBP_CELLULAR_RESPONSE_TO_COPPER_ION']) | set(BP['GOBP_CELLULAR_RESPONSE_TO_CADMIUM_ION']))
sets = dict(H); sets['METAL_ION_RESPONSE'] = metal; pickle.dump(sets, open('results2/genesets.pkl', 'wb'))
mg = [x for x in metal if x in T.index]; sub = T.loc[mg]; k = sub.notna().sum(); zm = (sub.mean() - T.mean()) / (T.std() / np.sqrt(k)); zm[k < 8] = np.nan
HALL = [c for c in S.columns if c.startswith('HALLMARK_')]; P = S[HALL].copy(); P['METAL_ION_RESPONSE'] = zm; PROG = list(P.columns)
X = A.join(P); X['n_prog'] = X[PROG].notna().sum(1)
X['magnitude'] = np.sqrt((X[HALL] ** 2).mean(1))
ok = X.n_prog >= 46
E = X[(X.role == 'ENM') & ~X.cotreatment & ok].copy()
R = dict(n_metal_genes=len(mg), n_programs=len(PROG))
R['atlas'] = dict(contrasts_total=int(len(A)), datasets_total=int(A.dataset.nunique()), scored=int(ok.sum()), enm_contrasts=int(len(E)), enm_datasets=int(E.dataset.nunique()), in_vitro=int((E.system == 'In vitro').sum()), in_vivo=int((E.system == 'In vivo').sum()),
                  ds_in_vitro=int(E[E.system == 'In vitro'].dataset.nunique()), ds_in_vivo=int(E[E.system == 'In vivo'].dataset.nunique()), n_classes=int(E.mat_class.nunique()), classes=E.mat_class.value_counts().to_dict(), comparators=int(((X.role == 'comparator') & ok).sum()), cotreat=int((X.cotreatment & ok).sum()),
                  biosystems_in_vitro=int(E[E.system == 'In vitro'].biosystem.nunique()), genes=int(T.shape[0]), lineage_vitro=E[E.system == 'In vitro'].lineage.value_counts().to_dict(), organisms=E.organism.value_counts().to_dict(),
                  size_known=int(E.size_nm.notna().sum()), zeta_known=int(E.zeta_water.notna().sum() ), coat_known=int(E.coated.notna().sum()), medium_known=int(E.protein_medium.notna().sum()), dose_series=int(E.dose_rank.notna().sum()))
def dsl(d, col):
    m = d.groupby('dataset')[col].mean().dropna()
    return dict(n=int(len(d)), ds=int(len(m)), mean=float(m.mean()), sem=float(m.sem()), frac_pos=float((m > 0).mean()), p_w=float(ss.wilcoxon(m).pvalue) if len(m) > 5 else None)
# 1 conserved responses
ST = pd.DataFrame([dict(program=c, **dsl(E, c)) for c in PROG]); ST['q'] = multipletests(ST.p_w, method='fdr_bh')[1]; ST = ST.sort_values('p_w'); ST.to_csv('results2/table_program_tests.csv', index=False)
R['conserved'] = dict(n_sig=int((ST.q < 0.05).sum()), n_up=int(((ST.q < 0.05) & (ST['mean'] > 0)).sum()), n_down=int(((ST.q < 0.05) & (ST['mean'] < 0)).sum()), top=ST.head(6)[['program', 'mean', 'frac_pos', 'q']].to_dict('records'))
for sysn, d in E.groupby('system'):
    s2 = pd.DataFrame([dict(program=c, **dsl(d, c)) for c in PROG]); s2['q'] = multipletests(s2.p_w, method='fdr_bh')[1]; s2.to_csv(f'results2/table_program_tests_{sysn.replace(" ", "_")}.csv', index=False); R['conserved_' + sysn] = int((s2.q < 0.05).sum())
a_, b_ = pd.read_csv('results2/table_program_tests_In_vitro.csv').set_index('program')['mean'], pd.read_csv('results2/table_program_tests_In_vivo.csv').set_index('program')['mean']
R['vitro_vivo_profile_rho'] = [float(x) for x in ss.spearmanr(a_, b_.reindex(a_.index))]
# 2 structure
Z = E[HALL].fillna(0); pca = PCA(6).fit(Z); sc = pca.transform(Z); E['PC1'] = sc[:, 0]; E['PC2'] = sc[:, 1]
load = pd.DataFrame(pca.components_[:3].T, index=HALL, columns=['PC1', 'PC2', 'PC3']); load.to_csv('results2/pca_loadings.csv')
R['pca'] = dict(var=pca.explained_variance_ratio_.round(3).tolist(), top1=load.PC1.abs().sort_values(ascending=False).index[:5].tolist(), top2=load.PC2.abs().sort_values(ascending=False).index[:5].tolist(), sign1=float(np.sign(load.PC1[load.PC1.abs().idxmax()])), sign2=float(np.sign(load.PC2[load.PC2.abs().idxmax()])))
# variance between studies per program
icc = {}
for c in PROG + ['magnitude']:
    try:
        m = smf.mixedlm(f'Q("{c}") ~ 1', E.dropna(subset=[c]), groups='dataset').fit(); v = float(m.cov_re.iloc[0, 0]); icc[c] = v / (v + m.scale)
    except Exception: icc[c] = np.nan
R['icc'] = icc; R['icc_median'] = float(np.nanmedian([icc[c] for c in PROG]))
# 3 profile similarity: same cells versus same material (cultured cells, units = study x material class, mean profile)
V = E[E.system == 'In vitro'].copy(); V['logt'] = np.log10(V.time_h.clip(lower=0.5))
U = V.groupby(['dataset', 'mat_class']).agg({**{c: 'mean' for c in PROG}, 'lineage': 'first', 'biosystem': 'first'}).reset_index()
prof = U[PROG].fillna(0).values; C = pd.DataFrame(prof.T).corr(method='spearman').values; n = len(U)
iu = np.triu_indices(n, 1); ds = U.dataset.values; diff_study = ds[iu[0]] != ds[iu[1]]
def cats(lin, cls, bio):
    sl = (lin[iu[0]] == lin[iu[1]]); sc_ = (cls[iu[0]] == cls[iu[1]]); sb = (bio[iu[0]] == bio[iu[1]]); return sl, sc_, sb
sim = C[iu]; sl, scl, sb = cats(U.lineage.values, U.mat_class.values, U.biosystem.values); m_ = diff_study
def summ(mask): return dict(n_pairs=int(mask.sum()), mean=float(sim[mask].mean()), median=float(np.median(sim[mask])))
R['similarity'] = dict(n_units=int(n), same_line=summ(m_ & sb), same_lineage=summ(m_ & sl), diff_lineage=summ(m_ & ~sl), same_class=summ(m_ & scl), diff_class=summ(m_ & ~scl),
                       same_class_diff_lineage=summ(m_ & scl & ~sl), diff_class_same_lineage=summ(m_ & ~scl & sl), same_both=summ(m_ & scl & sl), diff_both=summ(m_ & ~scl & ~sl), same_study_diff_class=summ(~diff_study & ~scl))
obs_l = sim[m_ & sl].mean() - sim[m_ & ~sl].mean(); obs_c = sim[m_ & scl].mean() - sim[m_ & ~scl].mean(); obs_b = sim[m_ & sb].mean() - sim[m_ & ~sb].mean()
rng = np.random.default_rng(0); cl = cc = cb = 0; NP = 5000
for _ in range(NP):
    p = rng.permutation(n); l2, c2, b2 = cats(U.lineage.values[p], U.mat_class.values[p], U.biosystem.values[p]); d2 = ds[p][iu[0]] != ds[p][iu[1]]
    cl += (sim[d2 & l2].mean() - sim[d2 & ~l2].mean()) >= obs_l; cc += (sim[d2 & c2].mean() - sim[d2 & ~c2].mean()) >= obs_c; cb += (sim[d2 & b2].mean() - sim[d2 & ~b2].mean()) >= obs_b
R['similarity'].update(effect_lineage=float(obs_l), p_lineage=float((cl + 1) / (NP + 1)), effect_class=float(obs_c), p_class=float((cc + 1) / (NP + 1)), effect_line=float(obs_b), p_line=float((cb + 1) / (NP + 1)))
pd.DataFrame(dict(sim=sim, diff_study=diff_study, same_lineage=sl, same_class=scl, same_line=sb)).to_csv('results2/pair_similarity.csv', index=False); U.to_csv('results2/units_in_vitro.csv', index=False)
# 4 dose and time (cultured cells)
d = V.dropna(subset=['dose_rank']); rows = []
for c in PROG + ['magnitude']:
    g = d.dropna(subset=[c, 'logt'])
    try: m = smf.mixedlm(f'Q("{c}") ~ dose_rank + logt', g, groups='dataset').fit(); rows.append(dict(program=c, coef=float(m.params['dose_rank']), se=float(m.bse['dose_rank']), p=float(m.pvalues['dose_rank']), n=int(len(g)), ds=int(g.dataset.nunique())))
    except Exception as e: pass
DS = pd.DataFrame(rows); DS['q'] = np.nan; msk = DS.program != 'magnitude'; DS.loc[msk, 'q'] = multipletests(DS[msk].p, method='fdr_bh')[1]; DS.to_csv('results2/table_dose.csv', index=False)
R['dose'] = dict(n=int(len(d)), ds=int(d.dataset.nunique()), n_sig=int((DS.q < 0.05).sum()), n_up=int(((DS.q < 0.05) & (DS.coef > 0)).sum()), magnitude=DS[DS.program == 'magnitude'].iloc[0].to_dict(), top=DS[msk].sort_values('p').head(8)[['program', 'coef', 'q']].to_dict('records'))
sl_ = []
for (dsn, tr, t), g in d.groupby(['dataset', 'treatment', 'time_h']):
    if g.dose_num.nunique() >= 2: q = g.sort_values('dose_num'); sl_.append(dict(dataset=dsn, treatment=tr, time_h=t, lo=q.magnitude.iloc[0], hi=q.magnitude.iloc[-1], lo_infl=q.HALLMARK_INFLAMMATORY_RESPONSE.iloc[0], hi_infl=q.HALLMARK_INFLAMMATORY_RESPONSE.iloc[-1], lo_tnf=q.HALLMARK_TNFA_SIGNALING_VIA_NFKB.iloc[0], hi_tnf=q.HALLMARK_TNFA_SIGNALING_VIA_NFKB.iloc[-1]))
SL = pd.DataFrame(sl_); SL.to_csv('results2/table_dose_series.csv', index=False); dsm = (SL.hi - SL.lo).groupby(SL.dataset).mean()
R['dose'].update(series=int(len(SL)), series_up=int((SL.hi > SL.lo).sum()), ds_up=int((dsm > 0).sum()), ds_n=int(len(dsm)), p_w_ds=float(ss.wilcoxon(dsm).pvalue), median_ratio=float(np.median(SL.hi / SL.lo)))
for nm, D in [('vitro', V), ('vivo', E[E.system == 'In vivo'].assign(logt=lambda q: np.log10(q.time_h.clip(lower=0.5))))]:
    g = D.dropna(subset=['logt']); m = smf.mixedlm('magnitude ~ logt', g, groups='dataset').fit(); R['time_mag_' + nm] = dict(coef=float(m.params['logt']), p=float(m.pvalues['logt']), n=int(len(g)), ds=int(g.dataset.nunique()))
    R['tbins_' + nm] = {str(k_): dsl(q, 'magnitude') for k_, q in g.groupby(pd.cut(g.time_h, [0, 6.5, 30, 24 * 7.5, 1e6], labels=['<=6 h', '12-24 h', '2-7 d', '>7 d']), observed=True)}
    R['tbins_infl_' + nm] = {str(k_): dsl(q, 'HALLMARK_INFLAMMATORY_RESPONSE') for k_, q in g.groupby(pd.cut(g.time_h, [0, 6.5, 30, 24 * 7.5, 1e6], labels=['<=6 h', '12-24 h', '2-7 d', '>7 d']), observed=True)}
# 5 lineage and material class effects per program (cultured cells; study-level units; Kruskal-Wallis)
def kw(group, min_ds=3):
    out = []
    u = V.groupby(['dataset', group])[PROG + ['magnitude']].mean().reset_index(); keep = u[group].value_counts(); u = u[u[group].isin(keep[keep >= min_ds].index)]
    for c in PROG + ['magnitude']:
        gs = [g[c].dropna().values for _, g in u.groupby(group)]; gs = [x for x in gs if len(x) >= min_ds]
        if len(gs) >= 2: h, p = ss.kruskal(*gs); nn = sum(len(x) for x in gs); out.append(dict(program=c, H=float(h), p=float(p), eps2=float((h - len(gs) + 1) / (nn - len(gs))), groups=len(gs), n_units=nn))
    o = pd.DataFrame(out); msk = o.program != 'magnitude'; o['q'] = np.nan; o.loc[msk, 'q'] = multipletests(o[msk].p, method='fdr_bh')[1]; return o
KL = kw('lineage'); KC = kw('mat_class'); KL.to_csv('results2/table_kw_lineage.csv', index=False); KC.to_csv('results2/table_kw_class.csv', index=False)
R['kw'] = dict(lineage_sig=int((KL.q < 0.05).sum()), class_sig=int((KC.q < 0.05).sum()), lineage_median_eps2=float(KL[KL.program != 'magnitude'].eps2.median()), class_median_eps2=float(KC[KC.program != 'magnitude'].eps2.median()), lineage_groups=int(KL.groups.max()), class_groups=int(KC.groups.max()),
               lineage_units=int(KL.n_units.max()), class_units=int(KC.n_units.max()), class_top=KC.sort_values('p').head(5)[['program', 'eps2', 'q']].to_dict('records'), lineage_top=KL.sort_values('p').head(5)[['program', 'eps2', 'q']].to_dict('records'),
               n_lineage_gt_class=int((KL.set_index('program').eps2.reindex(PROG) > KC.set_index('program').eps2.reindex(PROG)).sum()))
R['metal_by_class'] = {c: dsl(g, 'METAL_ION_RESPONSE') for c, g in V.groupby('mat_class') if g.dataset.nunique() >= 3}
R['infl_by_lineage'] = {c: dsl(g, 'HALLMARK_INFLAMMATORY_RESPONSE') for c, g in V.groupby('lineage') if g.dataset.nunique() >= 3}
R['mag_by_lineage'] = {c: dsl(g, 'magnitude') for c, g in V.groupby('lineage') if g.dataset.nunique() >= 3}
# shape, size, coating, protein in medium: per-program mixed models with lineage as covariate
V['fibre'] = (V.geometry == 'fibre').astype(float); V['logsize'] = np.log10(V.size_nm); V['lin'] = V.lineage
mods = {}
for nm, var in [('shape', 'fibre'), ('size', 'logsize'), ('coating', 'coated'), ('protein', 'protein_medium')]:
    g0 = V.dropna(subset=[var, 'logt']); ps = []; co = []
    for c in PROG:
        g = g0.dropna(subset=[c])
        try: m = smf.mixedlm(f'Q("{c}") ~ {var} + C(lin) + logt', g, groups='dataset').fit(); ps.append(float(m.pvalues[var])); co.append(float(m.params[var]))
        except Exception: ps.append(np.nan); co.append(np.nan)
    ps = np.array(ps); q = np.full(len(ps), np.nan); okp = ~np.isnan(ps); q[okp] = multipletests(ps[okp], method='fdr_bh')[1]
    mods[nm] = dict(n=int(len(g0)), ds=int(g0.dataset.nunique()), n_sig=int(np.nansum(q < 0.05)), min_q=float(np.nanmin(q)), sig=[PROG[i] for i in np.where(q < 0.05)[0]], n_nominal=int(np.nansum(ps < 0.05)))
    pd.DataFrame(dict(program=PROG, coef=co, p=ps, q=q)).to_csv(f'results2/table_mod_{nm}.csv', index=False)
R['mods'] = mods
# 6 particle versus dissolved ion: similarity of the whole program profile
ion = X[(X.mat_class == 'ionic control') & ok]; pr = []
for (dsn, t), di in ion.groupby(['dataset', 'time_h']):
    e = E[(E.dataset == dsn) & (E.time_h == t)]
    if len(e): pr.append(dict(dataset=dsn, time_h=t, ion=di[PROG].mean().values, particle=e[PROG].mean().values, mag_ion=float(di.magnitude.mean()), mag_particle=float(e.magnitude.mean())))
same = [ss.spearmanr(p['ion'], p['particle'], nan_policy='omit')[0] for p in pr]; cross = [ss.spearmanr(p['ion'], q['particle'], nan_policy='omit')[0] for p in pr for q in pr if p['dataset'] != q['dataset']]
rng = np.random.default_rng(1); obs = np.mean(same); cnt = 0
for _ in range(5000):
    perm = rng.permutation(len(pr)); cnt += np.mean([ss.spearmanr(pr[i]['ion'], pr[j]['particle'], nan_policy='omit')[0] for i, j in enumerate(perm)]) >= obs
R['particle_ion'] = dict(n=len(pr), ds=len(set(p['dataset'] for p in pr)), same_mean=float(np.mean(same)), same_median=float(np.median(same)), same_min=float(np.min(same)), cross_mean=float(np.mean(cross)), p_perm=float((cnt + 1) / 5001),
                         mag_rho=float(ss.spearmanr([p['mag_ion'] for p in pr], [p['mag_particle'] for p in pr])[0]))
pd.DataFrame(dict(dataset=[p['dataset'] for p in pr], time_h=[p['time_h'] for p in pr], profile_rho=same, mag_ion=[p['mag_ion'] for p in pr], mag_particle=[p['mag_particle'] for p in pr])).to_csv('results2/table_particle_ion.csv', index=False)
X.to_csv('results2/atlas_final.csv'); E.to_csv('results2/enm_final.csv'); json.dump(dict(PROG=PROG, HALL=HALL), open('results2/programs.json', 'w'))
json.dump(R, open('results2/stats.json', 'w'), indent=1, default=float)
for k_ in ['atlas', 'conserved', 'conserved_In vitro', 'conserved_In vivo', 'vitro_vivo_profile_rho', 'pca', 'icc_median', 'similarity', 'dose', 'time_mag_vitro', 'time_mag_vivo', 'tbins_vitro', 'kw', 'metal_by_class', 'infl_by_lineage', 'mag_by_lineage', 'mods', 'particle_ion']: print(k_, json.dumps(R[k_], default=float)[:1100])
