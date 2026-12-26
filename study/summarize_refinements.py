"""Summarize certificates after replay. Requires Python 3.12 and the standard library.
Usage: python summarize_refinements.py RESULTS [PATH_TO_TINY_JSON] > refined.json
"""
from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction as F
import sys, json

if not __debug__: raise RuntimeError("Run with assertions enabled")
root=Path(sys.argv[1])
read=lambda p:json.loads(p.read_text())
tiny=read(Path(sys.argv[2]) if len(sys.argv)>2 else root/'tiny.json')
special={(tiny['model'],x['query']):x for x in tiny['queries']}
zero={(x['case'],x['query']) for x in read(root/'faces.json')}
assert len(zero)==69 and len(special)==2 and zero.isdisjoint(special)
counts=defaultdict(Counter)
groups=defaultdict(list)
triples=defaultdict(set)
cases=defaultdict(set)
for path in sorted((root/'audits').glob('*.json')):
    doc=read(path)
    rep=doc['report']
    t,=[x['certificate'] for x in doc['certificates'] if x['scope']=='full' and x['kind']=='threshold']
    left=F(t['upper_exact'])
    for i,q in enumerate(read(root/'windows'/path.name)):
        kind='reference' if q['anchor_type']=='reference' else 'operating'
        keys=[kind,'pooled']
        if not q['supported']:
            for k in keys: counts[k]['unsupported']+=1
            continue
        name=(path.stem,i)
        left_refined=left
        choices=[int(s) for s,r in q['loss'].items() if r['kind']=='infinite' or F(r['lower_exact'])>left]
        assert len(choices)<=1
        if choices:
            sign=choices[0]
            loss=q['loss'][str(sign)]
            tag='inherited' if loss['kind']=='infinite' else 'finite'
            right=float('inf') if tag=='inherited' else F(loss['lower_exact'])
        elif name in special:
            info=special.pop(name)
            tag='finite'
            sign=info['sign']
            right=F(info['loss_exact'])
            assert F(info['f_upper'])<right
            # The original feasibility upper bound may exceed the refined loss.
            left_refined=F(info['f_upper'])
        else:
            zero.remove(name)
            tag='zero'
            sign=0
            right=None
        for k in keys:
            counts[k][tag]+=1
            if tag=='finite':
                cases[k].add(path.stem)
                triples[k].add((path.stem,q['anchor_id'],q['feature']))
                counts[k]['finite_'+rep['domain']]+=1
        groups[kind,rep['domain'],rep['fold'],q['anchor_type'],q['feature'],q['h']].append(
            (sign,left_refined,right))
assert not zero and not special
for (kind,*rest),rows in groups.items():
    assert len(rows)==5
    counts[kind]['supported_groups']+=1
    if abs(sum(s for s,l,r in rows))==5:
        counts[kind]['same_direction']+=1
        counts[kind]['shared_inner']+=int(max(l for s,l,r in rows)<min(r for s,l,r in rows))
for k in counts:
    counts[k]['fits_with_finite']=len(cases[k])
    counts[k]['distinct_fit_anchor_feature']=len(triples[k])
print(json.dumps(counts,sort_keys=True,indent=2))
