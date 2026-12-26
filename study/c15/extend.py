"""Rebuild independent-site primary/paired fits and window evidence, or replay without optimization."""
import argparse,json,sys,math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import pandas as pd
from run import run,replay,basis,FAMILIES, rowset
from mcsa import Model,reliability_window,verify_window

ROOT=None
def one_fit(key):
 domain,fold,family=key
 path=ROOT/(domain+'.csv');out=ROOT/'audits';prefix=out/f'{domain}_{fold}_{family}.json'
 if not prefix.exists():
  features=[k for k in pd.read_csv(path,nrows=1) if k not in ('target','record','group')]
  run(domain,path,out,fold,family,features)
 return replay(prefix)
def queries(d,r,z):
 ix=z['train_ids'];X=((d[r['features']].to_numpy(float)-r['input_mean'])/r['input_sd'])[ix]
 phi=basis(r['family'],X);assert np.array_equal(phi(X),z['P'])
 i=int(np.argmin((X*X).sum(1)));assert np.array_equal(X[i],r['anchor'])
 def row(i,j,h,kind):
  x=X[i];y=x.copy();y[j]+=h
  inside=bool((y>=X.min(0)).all() and (y<=X.max(0)).all())
  mask=np.ones(len(X),dtype=bool)
  if r['domain']=='whut':mask=d.group.to_numpy()[ix]!=d.group.iloc[ix[i]]
  else:
   dates=pd.to_datetime(d.record.iloc[ix],utc=True)
   mask=np.asarray(abs(dates-dates.iloc[i])>pd.Timedelta('1D'))
  counts=[int(np.sum(mask&(((X-v)**2).sum(1)<=1))) for v in (x,y)]
  support=inside and (bool(np.min(np.linalg.norm(X-y,axis=1))<=1) if kind=='reference' else min(counts)>=3)
  return dict(kind=kind,feature=r['features'][j],anchor_id=int(ix[i]),h=h,supported=support,inside=inside,neighbours=counts,phi0=phi(x)[0].tolist(),phi1=phi(y)[0].tolist())
 for j in (0,2):yield row(i,j,.25,'reference')
 key=1 if r['domain']=='whut' else 0
 for label,ids in zip(('low','middle','high'),np.array_split(np.argsort(X[:,key],kind='stable'),3)):
  i=ids[np.argmin(((X[ids]-np.median(X[ids],axis=0))**2).sum(1))]
  for j in range(3):
   for h in (.10,.25,.50):yield row(i,j,h,label)
def one_window(key):
 domain,fold,family=key
 prefix=f'{domain}_{fold}_{family}.json';path=ROOT/'audits'/prefix
 doc=json.loads(path.read_text());r=doc['report'];d=pd.read_csv(ROOT/(domain+'.csv'));out=ROOT/'windows'/prefix
 with np.load(path.with_suffix('.npz')) as z:
  m=Model(z['P'],z['Q'],z['b'],z['y'],z['a'],.001)
  t=next(c['certificate'] for c in doc['certificates'] if c['scope']=='full' and c['kind']=='threshold')
  q=list(queries(d,r,z));old=json.loads(out.read_text()) if out.exists() else None
  for k,row in enumerate(q):
   if old:assert all(old[k][x]==v for x,v in row.items())
   if row['supported']:
    args=m,.05,.01,row['phi0'],row['phi1'],row['h']
    result=old[k]['window'] if old else reliability_window(*args,threshold=t)
    assert verify_window(*args,result);row['window']=result
  if not old:out.write_text(json.dumps(q,allow_nan=False))
  print(prefix,len(q),sum(x['supported'] for x in q),'windows checked',flush=True)
def main():
 global ROOT
 a=argparse.ArgumentParser();a.add_argument('results',type=Path);a.add_argument('--workers',type=int,default=4);a.add_argument('--phase',choices=['fits','windows','replay'],default='fits');a.add_argument('--domains',nargs='+',default=['nist','whut','nist_alt','nist_bcpm']);ns=a.parse_args();ROOT=ns.results.resolve();(ROOT/'audits').mkdir(exist_ok=True);(ROOT/'windows').mkdir(exist_ok=True)
 keys=[(d,f,m) for d in ns.domains for f in [0,1,4] for m in FAMILIES]
 if ns.phase=='replay':assert all((ROOT/'audits'/f'{d}_{f}_{m}.json').exists() and (ROOT/'windows'/f'{d}_{f}_{m}.json').exists() for d,f,m in keys)
 with ProcessPoolExecutor(ns.workers) as p:
  if ns.phase in ('fits','replay'):
   checks=list(p.map(one_fit,keys));print('VERIFIED FITS',len(checks),'CERTIFICATES',sum(checks))
  if ns.phase in ('windows','replay'):list(p.map(one_window,keys))
if __name__=='__main__':main()
