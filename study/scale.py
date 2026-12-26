"""Runtime diagnostic: affine and normalized TSK, forward-addendum audit, nested prefixes.
Separate from accuracy and gate comparison; use median of 3 runs and verify every certificate."""
import sys,pathlib,time,csv,statistics,platform
import numpy as np
from mcsa import Model,verify_certificate
from mcsa.core import _Exact,_solve
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);rows=[]
for domain in ['battery','hydraulic','solar']:
 for family in ['affine','tsk']:
  z=np.load(root/f'{domain}_4_{family}.npz')
  N=len(z['a'])
  for n in sorted(set([64,128,256,min(512,N),N])):
   m=Model(z['P'],z['Q'][:n],z['b'],z['y'],z['a'][:n],.001)
   ts=[];vals=[]
   for _ in range(3):
    t=time.perf_counter();res=_solve(_Exact(m,.05,.01),'threshold');assert verify_certificate(m,res['certificate']);ts.append(time.perf_counter()-t);vals.append((res['lower'],res['upper']))
   rows.append(dict(domain=domain,family=family,rows=n,median_seconds=statistics.median(ts),min_seconds=min(ts),max_seconds=max(ts),width=max(b-a for a,b in vals),checks=3))
with out.open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(len(rows),'size settings',sum(r['checks'] for r in rows),'verified timing runs',platform.python_version(),platform.machine())
