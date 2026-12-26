"""Targeted, paired sensitivity on the frozen forward split of three primary tasks.
All five maps; middle anchor, all three prespecified operating features, h=.25.
One-factor changes, same input support, fixed original calibration tolerance.
Only lambda changes refit coefficients; a common shift changes only audit responses.
Every new numerical certificate is checked with the exact package verifier.
"""
from pathlib import Path
import json,sys
from collections import Counter
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from mcsa import Model,reliability_window,verify_window
from mcsa.core import _Exact,_solve
SCENARIOS={
 'base':(.001,.01,.05,0.),'lambda_low':(.0001,.01,.05,0.),'lambda_high':(.01,.01,.05,0.),
 'eta_low':(.001,.001,.05,0.),'eta_high':(.001,.05,.05,0.),
 'epsilon_low':(.001,.01,.025,0.),'epsilon_high':(.001,.01,.25,0.),
 'bias_minus':(.001,.01,.05,-.05),'bias_plus':(.001,.01,.05,.05)}
def classify(w,tau):
 f=Fraction(w['threshold']['upper_exact']);lf=Fraction(w['threshold']['lower_exact'])
 tau=Fraction.from_float(float(tau))
 finite=[];inherited=[]
 for s,r in w['loss'].items():
  if r['kind']=='infinite':inherited.append(s)
  elif r['kind']=='finite' and Fraction(r['lower_exact'])>f:finite.append(s)
 assert len(finite)+len(inherited)<=1
 sig=(inherited or finite or ['0'])[0]
 tag='inherited' if inherited else 'finite' if finite else 'no_positive_inner'
 right=None if not finite else Fraction(w['loss'][sig]['lower_exact'])
 protected=bool(sig!='0' and f<=tau and (right is None or tau<right))
 gate='compatible' if f<=tau else 'incompatible' if lf>tau else 'unresolved'
 exact_zero=bool(not inherited and not finite and all(r['kind']=='finite' and Fraction(r['upper_exact'])==lf for r in w['loss'].values()))
 return dict(tag=tag,sign=int(sig),width_lower=float(right-f) if right is not None else None,exact_zero=exact_zero,gate=gate,protected=protected)
def task(arg):
 source,out,stem,s=arg
 dest=out/(stem+'__'+s+'.json')
 if dest.exists():return json.loads(dest.read_text())
 lam,eta,eps,bias=SCENARIOS[s]
 with np.load(source/'audits'/(stem+'.npz')) as z:
  P,Q,b,y,a=[z[k] for k in ('P','Q','b','y','a')]
  if lam!=.001:b=np.linalg.solve(P.T@P/len(P)+lam*np.eye(P.shape[1]),P.T@y/len(P))
  if bias:a=a+bias
  model=Model(P,Q,b,y,a,lam)
  rows=json.loads((source/'windows'/(stem+'.json')).read_text())
  doc=json.loads((source/'audits'/(stem+'.json')).read_text())
  tau=doc['report']['tau'][-1]
  t=next(k['certificate'] for k in doc['certificates'] if k['kind']=='threshold' and k['scope']=='full') if s=='base' else _solve(_Exact(model,eps,eta),'threshold')['certificate']
  selection=[q for q in rows if q['anchor_type']=='middle' and q['h']==.25]
  assert len(selection)==3
  result=[]
  for q in selection:
   item={k:q[k] for k in ['feature','anchor_type','anchor_id','h','supported','phi0','phi1']}
   if q['supported']:
    args=(model,eps,eta,q['phi0'],q['phi1'],q['h'])
    w=dict(threshold=t,input=q['input'],loss=q['loss']) if s=='base' else reliability_window(*args,threshold=t)
    assert verify_window(*args,w),(stem,s,q['feature'])
    item.update(classify(w,tau),certificate=w)
   else:item.update(tag='unsupported')
   result.append(item)
  rec=dict(case=stem,scenario=s,lambda_=lam,eta=eta,epsilon=eps,bias=bias,original_tau_max=tau,rows=result)
  dest.write_text(json.dumps(rec,allow_nan=False))
  print(stem,s,'verified',dict(Counter(q['tag'] for q in result)),flush=True)
  return rec
def main():
 source,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True);workers=int(sys.argv[3]) if len(sys.argv)>3 else 4
 stems=sorted(f.stem for f in (source/'audits').glob('*_4_*.json'));assert len(stems)==15
 with ProcessPoolExecutor(workers) as p:
  rr=list(p.map(task,[(source,out,stem,s) for s in SCENARIOS for stem in stems]))
 base={(r['case'],q['feature']):q for r in rr if r['scenario']=='base' for q in r['rows']}
 summary={}
 for s in SCENARIOS:
  sub=[r for r in rr if r['scenario']==s];assert len(sub)==15
  c=Counter(q['tag'] for r in sub for q in r['rows'])
  detail={}
  for r in sub:
   for q in r['rows']:
    if q['supported']:
     b=base[r['case'],q['feature']]
     c['label_changed']+=int((q['tag'],q['sign'])!=(b['tag'],b['sign']))
     c['exact_zero']+=q['exact_zero'];c['protected_at_original_max']+=q['protected']
     c['gate_changed']+=int(q['gate']!=b['gate'])
     if q['tag']=='finite':
      detail.setdefault('finite_width_lower_SD',[]).append(q['width_lower'])
  summary[s]=dict(parameters=dict(zip(('lambda','eta','epsilon','bias_SD'),SCENARIOS[s])),counts=dict(c),detail=detail)
 (out/'summary.json').write_text(json.dumps(dict(selection='Three middle-anchor 0.25 SD contrasts per each of the 15 primary split-4 fits; fixed original maximum, all supported queries.',scenarios=summary),indent=2))
 print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
