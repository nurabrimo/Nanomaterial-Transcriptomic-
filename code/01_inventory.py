"""Inventory of the Saarimaki et al. collection: datasets, files, contrast sheets, metadata groups."""
import glob, os, json, zipfile, re
import pandas as pd
ROOT = os.path.expandvars('$NANO_ROOT/data/enm/ENM_public_data')
rows = []
for d in sorted(glob.glob(ROOT + '/*/*/*_files')):
    ds = os.path.basename(d).replace('_files', '')
    tech, cls = d.split('/')[-3], d.split('/')[-2]
    files = sorted(os.listdir(d))
    meta = [f for f in files if 'metadata' in f.lower()]
    unf = [f for f in files if 'unfiltered' in f.lower()]
    sheets = []
    for u in unf:
        with zipfile.ZipFile(os.path.join(d, u)) as z:
            wb = z.read('xl/workbook.xml').decode('utf8')
        sheets += re.findall(r'<sheet [^>]*name="([^"]+)"', wb)
    groups = []
    cols = []
    if meta:
        m = pd.read_csv(os.path.join(d, meta[0]), sep='\t', dtype=str)
        cols = list(m.columns)
        if 'group' in m: groups = sorted(m['group'].dropna().unique())
    rows.append(dict(ds=ds, tech=tech, cls=cls, files=files, n_sheets=len(sheets), sheets=sheets, groups=groups, meta_cols=cols))
json.dump(rows, open(os.path.expandvars('$NANO_ROOT/results/inventory.json'), 'w'), indent=1)
print(len(rows), 'datasets;', sum(r['n_sheets'] for r in rows), 'contrast sheets')
for r in rows:
    print(r['ds'], r['tech'], r['cls'], r['n_sheets'], '| files:', [f for f in r['files'] if not f.startswith('.')][:6])
import collections
print(collections.Counter(tuple(r['meta_cols']) for r in rows).most_common(8))
for r in rows[:101:9]:
    print('\n', r['ds']); print('  sheets:', r['sheets'][:8]); print('  groups:', r['groups'][:12])
