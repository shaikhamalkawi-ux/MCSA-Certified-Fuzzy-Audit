"""Public aggregates only; private numerical certificates stay in research archive."""
import sys,json,pathlib,csv,collections
from mcsa.decision import decision
from mcsa import Model,verify_effect
import numpy as np
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]); public=[]
for f in sorted((root/'audits').glob('*.json')):
 doc=json.loads(f.read_text());r=doc['report'];c=json.loads((root/'compare'/f.name).read_text());z=np.load(f.with_suffix('.npz'));m=Model(z['P'],z['P'],z['b'],z['y'],z['y'],.001)
 for cmp in c['comparisons']:assert verify_effect(m,.05,.01,cmp['phi0'],cmp['phi1'],cmp['h'],cmp['result'])
 q={k:r[k] for k in ('domain','fold','family','p','train_rows','calibration_rows','audit_rows','grid_rows','tau','rmse','mae','nrmse','seconds','states','effects')}
 q['singleton_bounds']=c['singleton_bounds'];q['training_only']=[{'feature':x['feature'],'status':x['training_only']} for x in c['comparisons']]
 q['actions']=[]
 for e in r['effects']:
  if e['scope']!='full':continue
  a=decision(r['states']['full']['gates'][1],e['status'],grid_gate=r['states']['grid']['gates'][1],mandatory=c['singleton_bounds'][1]['mandatory_singletons'])
  q['actions'].append({'feature':e['feature'],**a})
 public.append(q)
assert len(public)==45
D={'cases':public,'source_counts':{d:sum(1 for _ in csv.DictReader((root/(d+'.csv')).open())) for d in ('battery','hydraulic','solar')},'models':5,'folds':3,
 'notes':'Finite-record retrospective comparisons, not causal or physical calibration. Calibration envelopes are shared affine residual quantiles from held-out calibration group.'}
out.write_text(json.dumps(D,indent=2,allow_nan=False))
print('Matched training-only certificates replayed:',sum(len(q['training_only']) for q in public))
print('Decision actions:',dict(collections.Counter(a['action'] for q in public for a in q['actions'])))
