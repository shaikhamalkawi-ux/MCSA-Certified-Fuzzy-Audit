"""Compare archived-model replay with a reconstruction from public raw files."""
import sys, json
from pathlib import Path
from collections import Counter
root,other=[Path(x) for x in sys.argv[1:]]
n=Counter(); matches=Counter()
for path in sorted(other.glob('*.json')):
    if path.name.startswith('portfolio_'): continue
    d=json.loads((root/path.name).read_text());f=json.loads(path.read_text())
    assert d['family']==f['family'] and d['name']==f['name'] and not f['archive']
    for x,y in zip(d['gates'],f['gates'],strict=True):
        assert x['eps']==y['eps']
        for key in ['sparse','full','calibrated']:
            n['decisions']+=1;matches['decisions']+=int(x[key]['state']==y[key]['state'])
        n['mandatory_counts']+=1;matches['mandatory_counts']+=int(x['stats']['mandatory']['k']==y['stats']['mandatory']['k'])
    for x,y in zip(d['signs'],f['signs'],strict=True):
        assert x['j']==y['j']
        n['sign_pairs']+=1;matches['sign_pairs']+=int((x['sparse'],x['full'])==(y['sparse'],y['full']))
    print('Compared',path.name,flush=True)
assert n['decisions']>0
print('Totals',dict(n),'matched',dict(matches));assert n==matches

