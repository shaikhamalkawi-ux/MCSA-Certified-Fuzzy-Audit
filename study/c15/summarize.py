"""Exact rational interval accounting and paired meter checks. Run after extend.py replay."""
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
import json, math,sys
import numpy as np,pandas as pd
from run import rowset,FAMILIES

def f(x):return F(str(x))
def counter():return {'reference':Counter(),'operating':Counter()}
def as_float(x):return None if x is None else float(x)
def ceil_w(x):return math.ceil(x*1000)/1000
def compare(x,y,fold):
 assert x.drop(columns='target').equals(y.drop(columns='target'))
 train,cal,audit=rowset(x,fold);signed=(x.target-y.target).to_numpy();v=abs(signed)
 data={}
 for key,subset in [('calibration',cal),('audit',audit),('all',np.ones(len(x),bool))]:
  a=v[subset];s=signed[subset]
  data[key]=dict(n=len(a),signed_mean_W=float(np.mean(s)),median_abs_W=float(np.median(a)),q95_abs_W=ceil_w(float(np.quantile(a,.95))),max_abs_W=ceil_w(float(np.max(a))),rmse_W=float(np.sqrt(np.mean(s*s))))
 for key in ('q95_abs_W','max_abs_W'):
  h=data['calibration'][key]
  data['audit']['exceeds_'+key]=int(np.sum(v[audit]>h))
 return data
def wininfo(q,t,radii,taus):
 if not q['supported']:return dict(tag='unsupported')
 w=q['window'];assert w['threshold']==t
 lf,uf=f(t['lower_exact']),f(t['upper_exact'])
 assert 0<=lf<=uf
 finite=[];inherited=[];poss=[]
 for sign in ('1','-1'):
  L=w['loss'][sign]
  if L['kind']=='infinite':inherited.append(int(sign));continue
  if L['kind']=='open':poss.append(None);continue
  lo,hi=f(L['lower_exact']),f(L['upper_exact']);assert lf<=lo<=hi and uf>=lf
  poss.append(max(F(0),hi-lf))
  if lo>uf:finite.append((int(sign),lo))
 assert len(inherited)+len(finite)<=1
 status='inherited' if inherited else ('finite_inner' if finite else ('zero_proved' if len(poss)==2 and all(z==0 for z in poss) else 'no_inner_unresolved'))
 sig=inherited[0] if inherited else finite[0][0] if finite else 0
 rt=finite[0][1] if finite else None
 rad={}
 for key,x in radii.items():
  xi=f(x)
  rad[key]=dict(xi=float(xi),survives=bool(inherited or (finite and uf+xi<rt-xi)),protect_max=bool(sig and uf+xi<=f(taus[-1]) and (rt is None or f(taus[-1])<rt-xi)))
 return dict(tag=status,sign=sig,feas_lower=as_float(lf),feas_upper=as_float(uf),right_inner=as_float(rt),width_lower=as_float(rt-uf) if rt is not None else None,outer_width=as_float(max(poss,default=F(0))) if poss and None not in poss and not inherited else None,radii=rad)
def run(root):
 tables={d:pd.read_csv(root/(d+'.csv')) for d in ['nist','nist_alt','nist_bcpm','whut']}
 pair={}
 for fold in [0,1,4]:
  pair[str(fold)]={'CT_minus_shunt':compare(tables['nist'],tables['nist_alt'],fold),'CT_minus_BCPM':compare(tables['nist'],tables['nist_bcpm'],fold),'BCPM_minus_shunt':compare(tables['nist_bcpm'],tables['nist_alt'],fold)}
 res={'version':'C15','intake':json.loads((root/'intake.json').read_text()),'bcpm':json.loads((root/'bcpm_intake.json').read_text()),'pairs':pair,'domains':{},'cases':[]}
 by={}
 for domain in tables:
  cnt=counter();radcnt={k:Counter() for k in ('reference','operating')};gates=Counter();effects=Counter();rms=[]
  for fold in [0,1,4]:
   for family in FAMILIES:
    stem=f'{domain}_{fold}_{family}';doc=json.loads((root/'audits'/(stem+'.json')).read_text());r=doc['report'];t=next(c['certificate'] for c in doc['certificates'] if c['kind']=='threshold' and c['scope']=='full')
    assert len(r['effects'])==4 and r['audit_rows']>r['p']
    for i,x in enumerate(r['states']['full']['gates']):
     gates[f'{i}_{x}']+=1
     if x=='EMPTY' and r['states']['grid']['gates'][i]=='NONEMPTY':gates['sample_missed_empty']+=1
    for e in r['effects']:
     if e['scope']=='full':effects[e['status']]+=1
    rms.append(r['nrmse'])
    radii={'zero':0.,'sd_0p01':.01}
    W={}
    if domain=='nist':
     pp=pair[str(fold)]
     for other in ('CT_minus_shunt','CT_minus_BCPM'):
      for k in ['q95_abs_W','max_abs_W']:W[other+'_'+k]=pp[other]['calibration'][k]
     W['CT_instrument_220p4W']=220.4
    elif domain=='nist_bcpm':
     W['BCPM_500W']=500.;W['BCPM_100W_conditional']=100.
     for k in ['q95_abs_W','max_abs_W']:W['BCPM_minus_shunt_'+k]=pair[str(fold)]['BCPM_minus_shunt']['calibration'][k]
    for name,h in W.items():radii[name]=float(h/r['output_sd'])
    qa=json.loads((root/'windows'/(stem+'.json')).read_text());assert len(qa)==29
    infos=[]
    for q in qa:
     group='reference' if q['kind']=='reference' else 'operating';info=wininfo(q,t,radii,r['tau']);info.update({k:q[k] for k in ['kind','feature','h','supported','neighbours']})
     cnt[group][info['tag']]+=1
     for name,z in info.get('radii',{}).items():
      for metric,val in [('positive_inner',z['survives']),('protect_max',z['protect_max']),('finite_inner_survives',z['survives'] and info['tag']=='finite_inner')]:
       if val:radcnt[group][name+'_'+metric]+=1
     infos.append(info)
    case=dict(domain=domain,fold=fold,family=family,r=r,scenarios_W=W,windows=infos);res['cases'].append(case)
    by[domain,fold,family]=case
  res['domains'][domain]=dict(rows=len(tables[domain]),fits=15,window_counts=cnt,radius_counts=radcnt,gates=gates,effects=effects,nrmse_median=float(np.median(rms)),nrmse_range=[min(rms),max(rms)])
 comparisons={}
 for domain in ['nist_alt','nist_bcpm']:
  gate=Counter();eff=Counter();winc=Counter()
  for f0 in [0,1,4]:
   for m in FAMILIES:
    a,b=by['nist',f0,m],by[domain,f0,m]
    assert a['r']['input_mean']==b['r']['input_mean'] and a['r']['input_sd']==b['r']['input_sd']
    for x,y in zip(a['r']['states']['full']['gates'],b['r']['states']['full']['gates']):gate[x+'->'+y]+=1
    for x,y in zip([x for x in a['r']['effects'] if x['scope']=='full'],[x for x in b['r']['effects'] if x['scope']=='full']):
     assert x['feature']==y['feature'];eff[x['status']+'->'+y['status']]+=1
    for x,y in zip(a['windows'],b['windows']):
     assert x['kind']==y['kind'] and x['feature']==y['feature'] and x['supported']==y['supported']
     winc[x['tag']+'->'+y['tag']]+=1
  comparisons[domain]=dict(gates=gate,effects=eff,windows=winc)
 res['comparisons']=comparisons
 return res
if __name__=='__main__':
 r=run(Path(sys.argv[1]));print(json.dumps(r,indent=2,allow_nan=False))
