"""Release only aggregates; pilot excluded when full PAMY2 case is included."""
from pathlib import Path
from collections import Counter
import json, argparse
def read(root,complete=True):
    docs=[json.loads(p.read_text()) for p in sorted(Path(root).glob('stage*/*.json'))]
    docs=[d for d in docs if '_pilot' not in d['name']]
    assert len(docs)==15 if complete else len(docs)>=14
    return docs
def build(docs):
    cases=[]
    for d in docs:
        rows=sum(d['lens']); gates=[]
        for g,t in zip(d['gates'],d['temporal_sampling']):
            assert g['eps']==t['eps']
            entries=[{k:v[k] for k in ['b','design','hit_lower','hit_upper']} for v in t['bounds']]
            gates.append(dict(eps=g['eps'],grid=g['sparse']['state'],full=g['full']['state'],recal=g['calibrated']['state'],mandatory=sum(g['stats']['mandatory']['k']),nominal=sum(g['stats']['nominal']['k']),designs=entries))
        c=Counter(v['sparse']+' -> '+v['full'] for v in d['signs'])
        cases.append(dict(audit=d['name'],family=d['family'],rows=rows,strata=len(d['lens']),grid=d['verification']['grids'],gates=gates,scores={k:d['scores'][k] for k in ['tsk','linear','mean','persistence']},signs=dict(c),checks=d['verification']))
    allg=[g for c in cases for g in c['gates']]
    status=dict(audits=len(cases),rows=sum(c['rows'] for c in cases),strata=sum(c['strata'] for c in cases),grid_rows=sum(c['grid'] for c in cases),decisions=sum(c['checks']['decisions'] for c in cases),budget_cases=len(allg),grid_nonempty=sum(g['grid']=='NONEMPTY' for g in allg),full_nonempty=sum(g['full']=='NONEMPTY' for g in allg),recal_nonempty=sum(g['recal']=='NONEMPTY' for g in allg),ridge_wins=sum(c['scores']['linear']<c['scores']['tsk'] for c in cases))
    status['lost']=status['grid_nonempty']-status['full_nonempty']
    return dict(version='C08',scope='Finite-record, conditional audit; shared hardware and ordered strata are not independent populations; PAMY2 pilot excluded',status=status,audits=cases)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    d=build(read(a.results));a.out.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');print(d['status'])
