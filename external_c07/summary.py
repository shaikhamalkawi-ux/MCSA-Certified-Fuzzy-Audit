"""Generate aggregate study results from the private checked records."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import json,csv,sys,argparse,math
def load(root):
    files=['A'+str(k) for k in range(6)]+['D0','D1','D2']+[f'k{k}_v{v}' for k in [168,1002,2254] for v in [42,1100,4300]]+['E0','E1','S0','S1']
    return [json.loads((root/(k+'.json')).read_text()) for k in files]
def nice(x):
    return x[1:].replace('_v',' / ') if x.startswith('k') else x
def directed(x,u):
    f=float(x)
    if (F(f)<x if u else F(f)>x):f=math.nextafter(f,math.inf if u else -math.inf)
    return f
def stats(doc,root):
    rows=[]
    for g in doc['gates']:
        S=g['stats'];phase=S['phase'];sr=S['curve'][2][1:];c=doc['name']
        q=dict(family=doc['family'],fold=c,label=nice(c),eps=float(g['eps']),strata=len(doc['lens']),sparse_rows=128*len(doc['lens']),full_rows=sum(doc['lens']),tau=doc['tau'],dense_tau=doc['td'],sparse=g['sparse']['state'],full=g['full']['state'],recal=g['calibrated']['state'],grid_misses=g['grid_miss'],nominal=sum(S['nominal']['k']),scalar=g['scalar'],projection=g['ellipsoid'],mandatory=sum(S['mandatory']['k']),runs=sum(S['mandatory']['run']),recal_misses=g['calibrated_miss'],recal_mandatory=g['calibrated_bad'],sample95=S['s95'])
        if g['eps']=='0.05':
            for scenario in ['sparse','full']:
                counts=Counter(r[scenario] for r in doc['signs'])
                for val in ['PROTECTED','REVERSIBLE','WITHHELD','UNRESOLVED']:q[scenario+'_'+val.lower()]=counts[val]
        q["lengths"]=doc["lens"];q["excluded"]=S["mandatory"]["k"]
        q['witness_hi']=min([q['nominal']]+([sum(S['alternative']['k'])] if S['alternative'] else [])) if q['full']=='EMPTY' else 0
        q['witnesses']=1+int(S['alternative'] is not None)
        q['srs_base']=float(F(sr[0]));q['phase_base']=float(F(phase[0]))
        if doc['family']=='Silverbox' and g['eps']=='0.05':
            extras=json.loads((root/('portfolio_'+c+'.json')).read_text())
            p=extras['result']
            sr=[p['srs'],sr[1]];phase=[p['phase'],phase[1]]
            q['witnesses']=len(extras['candidates']);q['witness_hi']=min(p['violations'])
        for name,pair in [('srs',sr),('phase',phase)]:
            l,u=map(F,pair);assert 0<=l<=u<=1
            q[name+'_lo']=directed(l,False);q[name+'_hi']=directed(u,True);q[name+'_exact']=l==u
        rows.append(q)
    return rows
def summary(root,out):
    docs=load(root); rows=[r for d in docs for r in stats(d,root)]
    out.mkdir(exist_ok=True,parents=True)
    with open(out/'audit_summary.csv','w',newline='') as fd:
        w=csv.DictWriter(fd,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
    allrows=dict(version='C07',units='training-output SD',epsilons=[.01,.05,.10],rows=rows,silverbox_scores={d['name']:d['scores'] for d in docs if d['family']=='Silverbox'})
    (out/'c07_summary.json').write_text(json.dumps(allrows,indent=1,allow_nan=False))
    mid=[r for r in rows if r['eps']==.05]
    print('Total',sum(x['full_rows'] for x in mid),sum(x['sparse_rows'] for x in mid))
    print('State triplets',Counter((r['sparse'],r['full'],r['recal']) for r in rows))
    print('Width zero and empty, both',sum(r['full']=='EMPTY' and r['srs_exact'] and r['phase_exact'] for r in rows))
    print('Sharp deletion certificate',sum(r['witness_hi']==r['mandatory'] and r['full']=='EMPTY' for r in rows))
    print('Reduced vs complete',Counter((r['sparse'],r['full']) for d in docs for r in d['signs']))
    print('One row and multirow incompatibility',Counter((r['mandatory']==1,r['mandatory']>=2) for r in rows if r['full']=='EMPTY'))
    print('Worst archive reproduction discrepancy',max(x['error'] for x in docs))
    print('Observed >0 original misses with full admissible', [(r['fold'],r['nominal']) for r in mid if r['nominal'] and r['full']=='NONEMPTY'])
    for r in mid:print(r['fold'],r['sparse'],r['full'],r['recal'],r['srs_lo'],r['srs_hi'],r['phase_lo'],r['phase_hi'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--evidence',type=Path,required=True);a=p.parse_args()
    summary(a.evidence,a.out)

