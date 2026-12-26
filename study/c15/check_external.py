"""Independent implementation of numerical reconstruction and integer/rational certificate replay."""
import argparse,json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from independent import Replay,check,check_fit,directed,gate,dot

def check_case(job):
 root,path,with_windows=job
 data=json.loads(path.read_text());r=data['report']
 with np.load(path.with_suffix('.npz'),allow_pickle=False) as file:z=dict(file)
 err=check_fit(root,data,z,None)
 P,Q,b,a,y,G=[z[v] for v in ('P','Q','b','a','y','grid')]
 counts=Counter();tau=[F(str(t)) for t in r['tau']]
 for label,model in [('grid',Replay(P,Q[G],b,y,a[G])),('full',Replay(P,Q,b,y,a))]:
  t,=[q['certificate'] for q in data['certificates'] if q['scope']==label and q['kind']=='threshold'];L,U=model.replay(t);state=r['states'][label]
  check(state['threshold_lower']==directed(L,False) and state['threshold_upper']==directed(U,True),'threshold in report')
  check(state['gates']==[gate(v,(L,U)) for v in tau],'gate label')
  counts['thresholds']+=1;counts['gates']+=2
  for q in data['certificates']:
   if q['scope']!=label or q['kind']!='effect':continue
   c,_,_=model.effect(q,tau[-1],(t,(L,U)))
   vis,=[x for x in r['effects'] if x['scope']==label and x['feature']==q['feature']]
   check(abs(vis['nominal']-float(dot(c,model.b)))<1e-10,'nominal')
   for k in ('status','lower','upper','min_witness_upper','max_witness_lower'):check(vis.get(k)==q['result'].get(k),'published effect')
   counts['effects']+=1
  if label=='full' and with_windows:
   ws=json.loads((root/'windows'/path.name).read_text());check(len(ws)==29,'queries')
   for q in ws:
    if q['supported']:
     check(q['window']['threshold']==t,'window threshold')
     model.window(dict(q,input=q['window']['input'],loss=q['window']['loss']),(L,U),counts)
    else:check('window' not in q,'unsupported')
   counts['queries']+=len(ws)
 print(root.name,path.stem,err,dict(counts),flush=True)
 return err,counts
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('results',type=Path);a.add_argument('--workers',type=int,default=7);n=a.parse_args()
 roots=[(n.results,True),(n.results/'log_screen',False)]
 jobs=[(root,p,w) for root,w in roots for p in sorted((root/'audits').glob('*.json'))]
 check(len(jobs)==105,'all fits')
 with ProcessPoolExecutor(n.workers) as pool:rs=list(pool.map(check_case,jobs))
 counts=sum((v for e,v in rs),Counter());print('PASS',len(rs),'max reconstruction discrepancy',max(e for e,v in rs),'counts',dict(counts),flush=True)
