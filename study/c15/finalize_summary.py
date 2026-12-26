"""Merge extension and provider-log sensitivity, export compact reproducibility/app aggregates."""
import sys,json
from collections import Counter
from pathlib import Path
import pandas as pd,numpy as np
from run import FAMILIES
from summarize import compare
def run(root):
 d=json.loads((root/'c15_summary.json').read_text());d['source_log']=json.loads((root/'source_log.json').read_text());d['log_screen']={}
 S=root/'log_screen';D={k:pd.read_csv(S/(k+'.csv')) for k in ['nist','nist_alt','nist_bcpm']}
 d['log_screen_pairs']={}
 for fold in [0,1,4]:
  d['log_screen_pairs'][str(fold)]={a+'_'+b:compare(D[a],D[b],fold) for a,b in [('nist','nist_alt'),('nist','nist_bcpm'),('nist_bcpm','nist_alt')]}
 for domain in D:
  counts=Counter();gate_changes=Counter();effect_changes=Counter();rms=[]
  for fold in (0,1,4):
   for family in FAMILIES:
    path=f'{domain}_{fold}_{family}.json';a=json.loads((root/'audits'/path).read_text())['report'];b=json.loads((S/'audits'/path).read_text())['report']
    for i,(x,y) in enumerate(zip(a['states']['full']['gates'],b['states']['full']['gates'])):
     counts[f'{i}_{y}']+=1;gate_changes[f'{i}_{x}->{y}']+=1
    for x,y in zip([x for x in a['effects'] if x['scope']=='full'],[x for x in b['effects'] if x['scope']=='full']):
     effect_changes[x['status']+'->'+y['status']]+=1
    rms.append(b['nrmse'])
  d['log_screen'][domain]=dict(rows=len(D[domain]),fits=15,gates=counts,gate_changes=gate_changes,effect_changes=effect_changes,median_nrmse=float(np.median(rms)))
 def compact(c):
  return dict(domain=c['domain'],fold=c['fold'],family=c['family'],audit_rows=c['r']['audit_rows'],p=c['r']['p'],gates=c['r']['states']['full']['gates'],nrmse=c['r']['nrmse'],tau=c['r']['tau'],scenarios_W=c['scenarios_W'],windows=c['windows'])
 data={k:d[k] for k in ('version','domains','pairs','comparisons','source_log','log_screen','log_screen_pairs')}
 data['cases']=[compact(c) for c in d['cases']]
 data['installation_counts']={'nist_hours':d['domains']['nist']['rows'],'whut_windows':d['domains']['whut']['rows'],'primary_fits':60,'log_sensitivity_fits':45}
 (root/'c15_final.json').write_text(json.dumps(d,indent=2,allow_nan=False))
 (root/'validation.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False))
 # Human-readable row-level compact CSV without measurement rows.
 rows=[]
 for c in data['cases']:
  for i,q in enumerate(c['windows']):
   rows.append(dict(domain=c['domain'],fold=c['fold'],family=c['family'],query=i,kind=q['kind'],feature=q['feature'],step=q['h'],tag=q['tag'],sign=q.get('sign'),width_lower=q.get('width_lower'),feas_upper=q.get('feas_upper'),loss_lower=q.get('right_inner')))
 pd.DataFrame(rows).to_csv(root/'c15_windows.csv',index=False)
 print(json.dumps(d['log_screen'],indent=2))
if __name__=='__main__':run(Path(sys.argv[1]))
