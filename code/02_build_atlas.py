"""Read every curated contrast (limma results provided by Saarimaki et al.) into per-dataset tables.
Output: results/contrasts/<dataset>.pkl with dict(logFC=DataFrame genes x contrasts, t=..., P=..., info=DataFrame)"""
import glob, os, re, sys, pickle, warnings
import pandas as pd, numpy as np
from multiprocessing import Pool
warnings.filterwarnings('ignore')
ROOT = os.path.expandvars('$NANO_ROOT/data/enm/ENM_public_data')
OUT = os.path.expandvars('$NANO_ROOT/results/contrasts'); os.makedirs(OUT, exist_ok=True)

def match_group(name, groups):
    """Sheet names are '<treated group>-<control group>' truncated to 31 characters."""
    cands = [g for g in groups if name.startswith(g + '-')]
    if cands: return max(cands, key=len), 'exact'
    left = re.split(r'-(?=[Cc]ontrol)', name)[0]
    cands = [g for g in groups if g == left]
    if cands: return cands[0], 'left'
    cands = [g for g in groups if g.startswith(left) and not g.lower().startswith('control')]
    if len(cands) == 1: return cands[0], 'prefix'
    return None, 'unmatched'

def one(d):
    ds = os.path.basename(d).replace('_files', '')
    out = os.path.join(OUT, ds + '.pkl')
    if os.path.exists(out): return ds, 'cached', 0, 0
    files = [f for f in os.listdir(d) if not f.startswith(('.', '~'))]
    meta = pd.read_csv(os.path.join(d, [f for f in files if 'metadata' in f.lower()][0]), sep='\t', dtype=str)
    groups = sorted(meta['group'].dropna().unique())
    unf = sorted(f for f in files if 'unfiltered' in f.lower())
    lfc, tt, pp, info, seen = {}, {}, {}, [], set()
    for u in unf:
        x = pd.ExcelFile(os.path.join(d, u))
        for s in x.sheet_names:
            if s in seen: continue
            seen.add(s)
            df = x.parse(s)
            idc = 'ID' if 'ID' in df.columns else df.columns[-1]
            df = df.dropna(subset=[idc]).drop_duplicates(idc).set_index(idc)
            tcol = [c for c in df.columns if c.lower().startswith('t') or c.lower() == 'stat'][:1]
            pcol = [c for c in df.columns if c.lower() in ('p.value', 'pvalue', 'p.val')][:1]
            g, how = match_group(s, groups)
            key = ds + '|' + s
            lfc[key] = df['logFC'].astype(float)
            if tcol: tt[key] = df[tcol[0]].astype(float)
            if pcol: pp[key] = df[pcol[0]].astype(float)
            row = dict(key=key, dataset=ds, sheet=s, group=g, match=how, cols='|'.join(map(str, df.columns)), n_genes=len(df))
            if g is not None:
                m = meta[meta['group'] == g]
                for c in ['treatment', 'organism', 'biological_system', 'dose', 'dose_unit', 'time_point', 'time_point_unit', 'platform']:
                    if c in m: row[c] = m[c].iloc[0]
                row['n_treated'] = len(m)
            info.append(row)
    res = dict(logFC=pd.DataFrame(lfc), t=pd.DataFrame(tt), P=pd.DataFrame(pp), info=pd.DataFrame(info), meta=meta)
    pickle.dump(res, open(out, 'wb'))
    return ds, 'ok', len(info), sum(r['match'] == 'unmatched' for r in info)

if __name__ == '__main__':
    dirs = sorted(glob.glob(ROOT + '/*/*/*_files'))
    with Pool(8) as p:
        for r in p.imap_unordered(one, dirs):
            print(*r, flush=True)
