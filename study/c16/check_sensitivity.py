"""Independent integer/rational replay using the parameterized standalone checker.
The primary numerical solver and MCSA verifier are not imported."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json,sys,numpy as np
from independent import Replay,check
def job(arg):
 source,path=arg;d=json.loads(path.read_text());stem=d['case'];s=d['scenario']
 with np.load(source/'audits'/(stem+'.npz'),allow_pickle=False) as z:
  P,Q,b,y,a=[z[k] for k in ('P','Q','b','y','a')]
  if d['lambda_']!=.001:
   lam=d['lambda_'];b=np.linalg.solve(P.T@P/len(P)+lam*np.eye(P.shape[1]),P.T@y/len(P))
   # Independent augmented least-squares reconstruction checks the normal-equation fit.
   alt=np.linalg.lstsq(np.vstack([P/np.sqrt(len(P)),np.sqrt(lam)*np.eye(P.shape[1])]),np.r_[y/np.sqrt(len(P)),np.zeros(P.shape[1])],rcond=None)[0]
   check(np.max(np.abs(alt-b))<1e-8,'ridge reconstruction')
  if d['bias']:a=a+d['bias']
  r=Replay(P,Q,b,y,a,d['lambda_'],d['epsilon'],d['eta'])
  orig=[q for q in json.loads((source/'windows'/(stem+'.json')).read_text()) if q['anchor_type']=='middle' and q['h']==.25]
  check(len(orig)==len(d['rows'])==3,'query selection')
  counts=Counter();tau=F(float(d['original_tau_max']))
  for q,o in zip(d['rows'],orig):
   check(all(q[k]==o[k] for k in ['feature','anchor_type','anchor_id','h','supported','phi0','phi1']),'fixed queries')
   if not q['supported']:check(q['tag']=='unsupported','unsupported');counts['unsupported']+=1;continue
   w=q['certificate'];bounds=r.replay(w['threshold']);r.window(dict(q,input=w['input'],loss=w['loss']),bounds,counts)
   lo,hi=bounds
   good=[(int(s),v) for s,v in w['loss'].items() if v['kind']=='infinite' or v['kind']=='finite' and F(v['lower_exact'])>hi]
   check(len(good)<=1,'unique direction')
   sig,end=good[0] if good else (0,{})
   tag='inherited' if sig and end['kind']=='infinite' else 'finite' if sig else 'no_positive_inner'
   gate='compatible' if tau>=hi else 'incompatible' if tau<lo else 'unresolved'
   protect=bool(sig and tau>=hi and (tag=='inherited' or tau<F(end['lower_exact'])))
   check((tag,sig,gate,protect)==(q['tag'],q['sign'],q['gate'],q['protected']),'reported decisions')
   exact_zero=all(v['kind']=='finite' and F(v['upper_exact'])==lo for v in w['loss'].values())
   check(q['exact_zero']==exact_zero,'zero status')
   check((float(F(end['lower_exact'])-hi) if tag=='finite' else None)==q['width_lower'],'width')
  print(stem,s,dict(counts),flush=True)
  return counts
if __name__=='__main__':
 source,target=map(Path,sys.argv[1:3]);jobs=[(source,p) for p in sorted(target.glob('*__*.json'))];check(len(jobs)==135,'scenario count')
 with ProcessPoolExecutor(int(sys.argv[3]) if len(sys.argv)>3 else 5) as p:rs=list(p.map(job,jobs))
 records=[json.loads(p.read_text()) for _,p in jobs]
 base={(r['case'],q['feature']):q for r in records if r['scenario']=='base' for q in r['rows']}
 check(len(base)==45,'baseline completeness')
 summary=json.loads((target/'summary.json').read_text())['scenarios']
 check(len(summary)==9,'aggregate scenarios')
 for key,expected in summary.items():
  group=[r for r in records if r['scenario']==key];check(len(group)==15,'scenario rows')
  counts=Counter()
  for r in group:
   check((r['lambda_'],r['eta'],r['epsilon'],r['bias'])==tuple(expected['parameters'][k] for k in ('lambda','eta','epsilon','bias_SD')),'scenario parameters')
   for q in r['rows']:
    counts[q['tag']]+=1
    if q['supported']:
     o=base[r['case'],q['feature']]
     counts['label_changed']+=int((q['tag'],q['sign'])!=(o['tag'],o['sign']))
     counts['gate_changed']+=int(q['gate']!=o['gate'])
     counts['protected_at_original_max']+=int(q['protected']);counts['exact_zero']+=int(q['exact_zero'])
     if key.startswith('bias_'):
      u=F(q['certificate']['threshold']['upper_exact']);v=F(o['certificate']['threshold']['upper_exact'])
      check(abs(abs(float(u-v))-.05)<1e-9,'fixed-bias threshold displacement')
  check(counts==Counter(expected['counts']),'aggregate counts')
  actual_widths=sorted(q['width_lower'] for r in group for q in r['rows'] if q['tag']=='finite')
  check(actual_widths==sorted(expected['detail'].get('finite_width_lower_SD',[])),'aggregate widths')
 print('INDEPENDENT PASS',len(rs),dict(sum(rs,Counter())),'ALL AGGREGATES MATCH',flush=True)
