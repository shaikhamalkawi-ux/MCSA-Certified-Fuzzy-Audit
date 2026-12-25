"""Export only aggregate statuses and metrics from private C09 records."""
import argparse,json,csv
from pathlib import Path
from collections import Counter,defaultdict
REP={'FSM200','NanoDrone','F16_SineSw','ARTS_1Hz','PAMY2_Fast_full','PAMY2_Slow_full'}
def slim(g):
    return {k:g[k] if k in ('eps','eta') else g[k]['state'] for k in ('eps','eta','sparse','full','calibrated')}
def main(a):
    base={d['name']:d for p in a.base.glob('*.json') for d in [json.loads(p.read_text())]}
    models={(d['case'],d['model']):d for p in a.results.glob('*.json') for d in [json.loads(p.read_text())]}
    h=[json.loads(p.read_text()) for p in sorted(a.hannover.glob('Hannover_R7_fold*.json'))]
    assert len(base)==15 and len(models)==60 and len(h)==3
    assert all(len([k for k in models if k[0]==name]) ==4 for name in base)
    out=[];rows=[];totals={};counts=Counter();locked=Counter();extended=Counter()
    def detail(name,model,d,g):
        info=dict(case=name,model=model,rows=d['rows'],strata=d['strata'],rmse=d['scores']['tsk'],tau=d['tau'],tau_full=d['td'])
        return dict(**info,**slim(g))
    for name,b in sorted(base.items()):
        # The C08 original basis is shown once per budget; independent C09
        # w1 replay is used for alternative eta only, never double-counted.
        old=dict(case=name,model='w1',rows=sum(b['lens']),strata=len(b['lens']),scores=b['scores'],tau=b['tau'],td=b['td'])
        oldg=[dict(g,eta='0.01') for g in b['gates']]
        groups=[dict(model='w1',rmse=b['scores']['tsk'],tau=b['tau'],tau_full=b['td'],gates=[slim(g) for g in oldg])]
        rows.extend(detail(name,'w1',old,g) for g in oldg)
        for model in ('linear','w0.5','w2','w1'):
            if (name,model) not in models:continue
            d=models[name,model];counts.update(d['verification']);(locked if name in REP or model=='linear' else extended).update(d['verification'])
            if model=='w1':
                alt=[g for g in d['gates'] if g['eta']!='0.01']
                groups[0]['gates'].extend(slim(g) for g in alt)
                rows.extend(detail(name,model,d,g) for g in alt)
            else:
                groups.append(dict(model=model,rmse=d['scores']['tsk'],tau=d['tau'],tau_full=d['td'],gates=[slim(g) for g in d['gates']]))
                rows.extend(detail(name,model,d,g) for g in d['gates'])
        out.append(dict(case=name,family=b['family'],rows=sum(b['lens']),strata=len(b['lens']),models=groups))
    for label in ('linear','w1','w0.5','w2'):
        sel=[r for r in rows if r['model']==label and r['eta']=='0.01']
        totals[label]=dict(budget_cases=len(sel),**{k:dict(Counter(r[k] for r in sel)) for k in ('sparse','full','calibrated')},loss=sum(r['sparse']=='NONEMPTY' and r['full']=='EMPTY' for r in sel))
    paired={}
    for label in ('linear','w0.5','w2'):
        sel=[r for r in rows if r['model']==label and r['eta']=='0.01']
        ref={(r['case'],r['eps']):r for r in rows if r['model']=='w1' and r['eta']=='0.01'}
        paired[label]={k:dict(Counter(ref[r['case'],r['eps']][k]+'→'+r[k] for r in sel)) for k in ('sparse','full','calibrated')}
    etac={}
    for et in ('0.001','0.10'):
        rr=[r for r in rows if r['model']=='w1' and r['eta']==et]
        ref={r['case']:r for r in rows if r['model']=='w1' and r['eta']=='0.01' and r['eps']=='0.05'}
        etac[et]={k:dict(Counter(ref[r['case']][k]+'→'+r[k] for r in rr)) for k in ('sparse','full','calibrated')}
    hist=[];hc=Counter();hrows=[];hsigns=Counter()
    for d in h:
        hc.update(d['verification'])
        hs=Counter(s['sparse']+'→'+s['full'] for s in d['signs']);hsigns.update(hs)
        hg=[]
        for g,tem in zip(d['gates'],d['temporal_sampling']):
            s=dict(**slim(dict(g,eta='0.01')),mandatory=sum(g['stats']['mandatory']['k']),nominal=sum(g['stats']['nominal']['k']),designs=[{k:x[k] for k in ('b','design','hit_lower','hit_upper')} for x in tem['bounds']])
            hg.append(s);hrows.append(dict(case=d['name'],rows=sum(d['lens']),strata=len(d['lens']),tau=d['tau'],tau_full=d['td'],tsk=d['scores']['tsk'],ridge=d['scores']['linear'],**{k:v for k,v in s.items() if k!='designs'}))
        hist.append(dict(case=d['name'],rows=sum(d['lens']),strata=len(d['lens']),rmse=d['scores']['tsk'],ridge=d['scores']['linear'],tau=d['tau'],tau_full=d['td'],gates=hg,signs=dict(hs)))
    assert sum(x['rows'] for x in hist)==13938284
    summary=dict(version='C09',source_cases=15,architecture_runs=len(models),verification=dict(counts),locked_verification=dict(locked),exploratory_extension_verification=dict(extended),locked_width_eta_cases=sorted(REP),baseline=totals,paired=paired,eta_changes=etac,hannover_verification=dict(hc),hannover_signs=dict(hsigns),audits=out,hannover=hist)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/'c09_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    for name,records in [('C09_Model_Sensitivity.csv',rows),('C09_Hannover_Retrospective.csv',hrows)]:
        with (a.out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    (a.out/'C09_Summary_Totals.json').write_text(json.dumps({k:v for k,v in summary.items() if k not in ('audits','hannover')},indent=2,allow_nan=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',type=Path,required=True);p.add_argument('--results',type=Path,required=True);p.add_argument('--hannover',type=Path,required=True);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
