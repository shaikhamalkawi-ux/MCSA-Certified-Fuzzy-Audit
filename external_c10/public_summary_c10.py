"""Build public aggregates only (exclude raw measurements, row IDs, fitted arrays, certificates)."""
import argparse,json,csv
from pathlib import Path
from collections import Counter
from fractions import Fraction as F

def build(result,base):
    curves=[];variants=[];joint=[];counts=Counter()
    for p in sorted((result/'sensitivity').glob('*.json')):
        j=json.loads(p.read_text());counts.update(j['verification'])
        if 'variant' in j:
            variants.append({k:j[k] for k in ('case','variant','n_coeff','lam','tau','td','base_tau','rmse','base_rmse')}|{'gates':{g['label']:g['gate']['state'] for g in j['gates']}})
        else:
            curves.append({k:j[k] for k in ('case','tau','td','rows')}|{'gates':[{'alpha':g['label'].rsplit('_',1)[0],'scope':g['scope'],'tau':g['tau'],'state':g['gate']['state'],'reused':g['gate']['proof']=='C09_REUSED'} for g in j['gates']]})
    assert len(curves)==15 and len(variants)==24
    for p in sorted((result/'joint').glob('*.json')):
        j=json.loads(p.read_text());c=json.loads((result/'compressed'/p.name).read_text())
        joint.append({k:j[k] for k in ('case','eps','scope','tau','eligible_rows','nominal_rows','misses','covered_misses','uncovered_misses','subset_size','status')}|dict(direction_count=len(j['directions']),support_size=c['support_size'],strict_empty=c['strict_empty'],margin=c['margin'],cardinality_minimal=c['cardinality_minimal']))
    assert len(joint)==4
    levels=['-0.25','0','0.25','0.50','0.75','1','1.25']
    curve_totals=[dict(alpha=l,**{s:dict(Counter(g['state'] for c in curves for g in c['gates'] if g['alpha']==l and g['scope']==s)) for s in ('grid','full')}) for l in levels]
    mods=['n2','n5','lam0.0001','lam0.01']
    model_totals=[]
    rep=sorted(set(x['case'] for x in variants))
    for m in mods:
        rows=[r for r in variants if r['variant']==m]
        model_totals.append(dict(variant=m,n=len(rows),rmse_lower=sum(r['rmse']<r['base_rmse'] for r in rows),**{s:dict(Counter(r['gates'][s] for r in rows)) for s in ('grid','full','wider','common')}))
    old=[json.loads((base/(c+'__w1.json')).read_text()) for c in rep]
    old=[next(q for q in c['gates'] if F(q['eps'])==F('.05') and F(q['eta'])==F('.01')) for c in old]
    baseline=dict(variant='baseline',n=len(rep),rmse_lower=0,**{s:dict(Counter(r[k]['state'] for r in old)) for s,k in [('grid','sparse'),('full','full'),('wider','calibrated'),('common','full')]})
    return dict(version='C10',source_cohorts=len(curves),new_model_fits=len(variants),new_verified=counts['verified'],reused=sum(g['reused'] for c in curves for g in c['gates']),unresolved=counts.get('unresolved',0),proof_counts=dict(counts),curves=curves,curve_totals=curve_totals,variants=variants,model_totals=[baseline]+model_totals,joint=joint)
def write(d,out):
    out.mkdir(parents=True,exist_ok=True)
    (out/'c10_summary.json').write_text(json.dumps(d,indent=2,allow_nan=False))
    def csvfile(file,rows):
        with (out/file).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    csvfile('C10_Envelope_Sensitivity.csv',[{k:c[k] for k in ('case','rows')}|g for c in d['curves'] for g in c['gates']])
    csvfile('C10_Model_Sensitivity.csv',[{k:v for k,v in j.items() if k!='gates'}|j['gates'] for j in d['variants']])
    csvfile('C10_Joint_Conflict.csv',d['joint'])
    print({k:v for k,v in d.items() if k not in ('curves','variants')})
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',type=Path,required=True);p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();write(build(a.results,a.base),a.out)
