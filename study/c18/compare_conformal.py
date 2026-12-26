"""Frozen-fit paired comparison. No optimization, model refit or new source records."""
from pathlib import Path
import argparse, csv, json, math, hashlib
from fractions import Fraction as F
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
from run import basis

LEVELS=(80,90,95)
DOMAINS=('battery','hydraulic','solar','nist','nist_alt','nist_bcpm','whut')
def exact_pred(phi,b):
    return [sum(F(float(x))*F(float(y)) for x,y in zip(row,b,strict=True)) for row in phi]
def quantile(scores,coverage):
    n=len(scores);k=math.ceil((n+1)*coverage)
    return k, None if k>n else sorted(scores)[k-1]
def sign(x):return '+' if x>0 else '-' if x<0 else '0'
def bounds(x):return F(x['lower_exact']),F(x['upper_exact'])
def mcsa(t,loss,tau):
    if tau is None:return 'no_finite_radius'
    lf,uf=bounds(t)
    if tau<lf:return 'incompatible'
    if tau<uf:return 'unresolved_gate'
    for s, v in loss.items():
        if v['kind']=='infinite' or bounds(v)[0]>tau:return 'protected_'+('+' if s=='1' else '-')
    if all(v['kind']=='finite' and bounds(v)[1]<=tau for v in loss.values()):return 'no_strict_sign'
    return 'unresolved_sign'
def group_pairs(data,ai):
    groups=data.group.to_numpy()[ai]; out=[]
    for g in sorted(set(groups)):
        ids=np.flatnonzero(groups==g)
        out.extend(zip(ids[::2],ids[1::2]))
    return list(out)
def interval_score(y,p,q,alpha):
    err=np.abs(y-p);return 2*q+2/alpha*np.maximum(err-q,0)

def one(root,f,perm_reps):
    doc=json.loads(f.read_text());r=doc['report'];domain=r['domain']
    qs=json.loads((root/'windows'/f.name).read_text())
    d=pd.read_csv(root/(domain+'.csv'))
    with np.load(f.with_suffix('.npz'),allow_pickle=False) as z:
        X=(d[r['features']].to_numpy(float)-np.array(r['input_mean']))/np.array(r['input_sd'])
        Y=(d.target.to_numpy(float)-r['output_mean'])/r['output_sd']
        tr,ci,ai=z['train_ids'],z['cal_ids'],z['audit_ids'];beta=z['b']
        assert not set(tr)&set(ci) and not set(tr)&set(ai) and not set(ci)&set(ai)
        phi=basis(r['family'],X[tr]);P,C,Q=phi(X[tr]),phi(X[ci]),phi(X[ai])
        assert np.array_equal(P,z['P']) and np.array_equal(Q,z['Q'])
        assert np.array_equal(Y[ai],z['a']) and np.array_equal(Y[tr],z['y'])
        pc,pa=exact_pred(C,beta),exact_pred(Q,beta)
        yc,ya=[F(float(x)) for x in Y[ci]],[F(float(x)) for x in Y[ai]]
        rc=sorted(abs(x-y) for x,y in zip(pc,yc,strict=True));ra=[abs(x-y) for x,y in zip(pa,ya,strict=True)]
        pairs=group_pairs(d,ai)
        pdelta=[pa[j]-pa[i] for i,j in pairs];ydelta=[ya[j]-ya[i] for i,j in pairs]
        full=next(x['certificate'] for x in doc['certificates'] if x['scope']=='full' and x['kind']=='threshold')
        fitrows=[];qrows=[];pfis=[]
        for level in LEVELS:
            alpha=F(100-level,100)
            k0,q0=quantile(rc,1-alpha);kp,qp=quantile(rc,1-alpha/2)
            record={'domain':domain,'fold':r['fold'],'family':r['family'],'level':level,'cal_n':len(ci),'audit_n':len(ai),'pairs_n':len(pairs),
                    'marginal_rank':k0,'marginal_radius':None if q0 is None else float(q0),'marginal_radius_exact':None if q0 is None else str(q0),
                    'marginal_covered':sum(q0 is None or v<=q0 for v in ra),
                    'endpoint_rank':kp,'endpoint_radius':None if qp is None else float(qp),'endpoint_radius_exact':None if qp is None else str(qp),
                    'endpoint_covered':sum(qp is None or v<=qp for v in ra),
                    'all_record_covered':all(qp is None or v<=qp for v in ra),
                    'full_gate': 'no_finite_radius' if qp is None else 'incompatible' if qp<bounds(full)[0] else 'compatible' if qp>=bounds(full)[1] else 'unresolved',
                    'pair_covered':sum(qp is None or abs(x-y)<=2*qp for x,y in zip(pdelta,ydelta,strict=True)),
                    'pair_decisive':sum(qp is not None and abs(x)>2*qp for x in pdelta),
                    'pair_correct':sum(qp is not None and abs(x)>2*qp and sign(x)==sign(y) for x,y in zip(pdelta,ydelta,strict=True))}
            fitrows.append(record)
            for j,w in enumerate(qs):
                kind=w.get('anchor_type',w.get('kind'));common=dict(domain=domain,fold=r['fold'],family=r['family'],level=level,index=j,kind=kind,feature=w['feature'],h=w['h'],supported=w['supported'])
                if not w['supported']:
                    qrows.append(dict(common,cp='unsupported',mcsa='unsupported'));continue
                u,v=exact_pred([w['phi0'],w['phi1']],beta);delta=v-u
                cp=sign(delta) if qp is not None and abs(delta)>2*qp else 'abstain'
                win=w.get('window',w)
                verdict=mcsa(full,win['loss'],qp)
                qrows.append(dict(common,nominal_change=float(delta),cp=cp,mcsa=verdict,cp_radius=None if qp is None else float(2*qp)))
            # Test-permutation interval score adaptation of Mehdiyev et al.; no sign interpretation.
            if level==90 and q0 is not None:
                qf=float(q0);p=np.asarray([float(v) for v in pa]);y=Y[ai]
                base=np.mean(interval_score(y,p,qf,float(alpha)))
                for j,feat in enumerate(r['features']):
                    rng=np.random.default_rng(180027+1000*r['fold']+101*j) # identical permutations across families for each case
                    scores=[];covers=[]
                    for rep in range(perm_reps):
                        xx=X[ai].copy();xx[:,j]=xx[rng.permutation(len(xx)),j]
                        pred=phi(xx)@beta
                        scores.append(float(np.mean(interval_score(y,pred,qf,float(alpha)))-base))
                        covers.append(float(np.mean(np.abs(y-pred)<=qf)))
                    pfis.append(dict(domain=domain,fold=r['fold'],family=r['family'],feature=feat,reps=perm_reps,base_score=float(base),delta_score_mean=float(np.mean(scores)),delta_score_sd=float(np.std(scores,ddof=1)),permuted_coverage_mean=float(np.mean(covers))))
    return fitrows,qrows,pfis

def summarize(fits,queries,pfi):
    out={'schema':'paired-conformal-v1','levels':list(LEVELS),'domains':{},'fit_count':len(fits)//len(LEVELS),'permutation_repeats':pfi[0]['reps']}
    for domain in DOMAINS:
        out['domains'][domain]={}
        for level in LEVELS:
            ff=[x for x in fits if x['domain']==domain and x['level']==level]
            qq=[x for x in queries if x['domain']==domain and x['level']==level and x['kind']!='reference' and x['supported']]
            cross=Counter((('decisive' if x['cp'] in ('+','-') else 'abstain'),x['mcsa']) for x in qq)
            s={k:sum(x[k] for x in ff) for k in ('cal_n','audit_n','pairs_n','marginal_covered','endpoint_covered','pair_covered','pair_decisive','pair_correct','all_record_covered')}
            s.update(fits=len(ff),finite_endpoint=sum(x['endpoint_radius'] is not None for x in ff),gates=dict(Counter(x['full_gate'] for x in ff)),supported=len(qq),
                     cp_calls=sum(x['cp'] in ('+','-') for x in qq),mcsa_calls=sum(x['mcsa'].startswith('protected_') for x in qq),
                     both=sum(x['cp'] in ('+','-') and x['mcsa'].startswith('protected_') for x in qq),
                     same=sum(x['cp'] in ('+','-') and x['mcsa']=='protected_'+x['cp'] for x in qq),
                     cross={a+'|'+b:c for (a,b),c in sorted(cross.items())})
            s['finite_endpoint_median']=float(np.median([x['endpoint_radius'] for x in ff if x['endpoint_radius'] is not None])) if s['finite_endpoint'] else None
            out['domains'][domain][str(level)]=s
    # Finite global band at 90% under a simple Bonferroni allocation; these
    # audit counts are chosen independently of their recorded target values.
    main90=[x for x in fits if x['level']==90]
    out['record_bonferroni_90_finite']=sum(math.ceil((x['cal_n']+1)*(1-F(1,10*x['audit_n'])))<=x['cal_n'] for x in main90)
    assert all(not x['all_record_covered'] or x['endpoint_radius'] is None or x['full_gate']=='compatible' for x in fits)
    out['pfi90']={}
    for domain in DOMAINS:
        selected=[x for x in pfi if x['domain']==domain]
        out['pfi90'][domain]=[{'feature':feat,'mean_score_change':float(np.mean([x['delta_score_mean'] for x in selected if x['feature']==feat])),'fits':sum(x['feature']==feat for x in selected)} for feat in sorted({x['feature'] for x in selected})]
    return out

def write_csv(path,rows):
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('out',type=Path);p.add_argument('--permutations',type=int,default=20);args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True);fits=[];queries=[];pfi=[]
    for rd in ('results','results_C15'):
        root=args.archive/rd
        for f in sorted((root/'audits').glob('*.json')):
            a,b,c=one(root,f,args.permutations);fits.extend(a);queries.extend(b);pfi.extend(c); print(f.stem,len(a),len(b),flush=True)
    assert len(fits)==105*3 and len(queries)==105*29*3
    for fn,rs in [('fits.csv',fits),('queries.csv',queries),('pfi.csv',pfi)]:write_csv(args.out/fn,rs)
    out=summarize(fits,queries,pfi);(args.out/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('Completed',len(fits),'fit-level evaluations',len(queries),'query-level evaluations',len(pfi),'permutation-feature evaluations')
if __name__=='__main__':main()
