"""Independent reconstruction of C18 tables; no project solver or comparator imports.
Uses numerical reconstruction of new calibration features plus exact integer dot
products for archived evaluation matrices, order ranks and certificate comparisons.
"""
import csv,json,math,sys
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
import numpy as np

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def dot_exact(X,b):
    # A common binary scale for each block avoids Fraction multiplication per term.
    D=max(float(x).as_integer_ratio()[1] for x in np.r_[np.asarray(X).ravel(),b])
    def i(x):
        a,z=float(x).as_integer_ratio();return a*(D//z)
    ib=list(map(i,b))
    return [F(sum(i(x)*y for x,y in zip(row,ib)),D*D) for row in X]
def rank(n,level,endpoint):
    # ceil((n+1)*(1-alpha[/2])) with integer-only arithmetic
    den=200 if endpoint else 100;num=(100+level) if endpoint else level
    return ((n+1)*num+den-1)//den
def exact_or_none(x):return None if x=='' else F(x)
def compare(root,out):
    rows=read(out/'fits.csv');queries=read(out/'queries.csv');pfi=read(out/'pfi.csv')
    R={(v['domain'],int(v['fold']),v['family'],int(v['level'])):v for v in rows}
    Q={(v['domain'],int(v['fold']),v['family'],int(v['level']),int(v['index'])):v for v in queries}
    nfit=nrow=nqueries=npfi=0;max_q_error=0.;max_basis_error=0.;max_pfi_error=0.
    for folder in ['results','results_C15']:
        dr=root/folder
        for path in sorted((dr/'audits').glob('*.json')):
            doc=json.loads(path.read_text());r=doc['report'];d=read(dr/(r['domain']+'.csv'))
            with np.load(path.with_suffix('.npz'),allow_pickle=False) as z:
                at=(r['domain'],r['fold'],r['family']);tr,ci,ai=z['train_ids'],z['cal_ids'],z['audit_ids'];beta=z['b']
                raw=np.array([[float(k[v]) for v in r['features']+['target']] for k in d])
                scale=np.array(r['input_sd']+[r['output_sd']]);center=np.array(r['input_mean']+[r['output_mean']])
                X=(raw-center)/scale;tx=X[tr,:-1];g=np.array([int(k['group']) for k in d])
                # independently reconstruct grouping and split membership
                fold=np.searchsorted(np.unique(g),g)%5;c=(r['fold']+1)%5 if r['fold']!=4 else 3
                assert np.array_equal(ai,np.flatnonzero(fold==r['fold'])) and np.array_equal(ci,np.flatnonzero(fold==c))
                assert all(fold[t] not in (r['fold'],c) for t in tr)
                ids=np.linspace(0,len(tr)-1,6).astype(int);centers=tx[ids]
                dist=lambda x: np.sum((x[:,None,:]-centers[None,:,:])**2,axis=2)
                width=max(.1,np.median(dist(tx)))
                def bfun(x):
                    a=np.column_stack((np.ones(len(x)),x))
                    if r['family']=='affine':return a
                    if r['family']=='quadratic':return np.column_stack((a,x*x))
                    if r['family']=='hinge_spline':return np.column_stack((a,*[np.maximum(x-np.percentile(tx,p,axis=0),0) for p in [25,50,75]]))
                    if r['family']=='rbf':return np.column_stack((a,np.exp(-dist(x)/width)))
                    w=np.exp(-dist(x)[:,::2]/width);w=w/w.sum(1,keepdims=True);return (w[:,:,None]*a[:,None,:]).reshape(len(x),-1)
                calc=bfun(X[ci,:-1]);ev=bfun(X[ai,:-1]);err=float(np.max(abs(ev-z['Q'])));assert err<1e-9;max_basis_error=max(max_basis_error,err)
                residuals=np.sort(np.abs(calc.astype(np.longdouble)@beta.astype(np.longdouble)-X[ci,-1].astype(np.longdouble)))
                pred=dot_exact(z['Q'],beta);y=list(map(lambda x:F(float(x)),z['a']))
                residual=[abs(a-b) for a,b in zip(pred,y)]
                pairs=[]
                for group in np.unique(g[ai]):
                    ii=np.flatnonzero(g[ai]==group);pairs.extend([(int(ii[j]),int(ii[j+1])) for j in range(0,len(ii)-1,2)])
                dp=[pred[j]-pred[i] for i,j in pairs];dy=[y[j]-y[i] for i,j in pairs]
                cert=next(k['certificate'] for k in doc['certificates'] if k['scope']=='full' and k['kind']=='threshold');lo,hi=F(cert['lower_exact']),F(cert['upper_exact'])
                windows=json.loads((dr/'windows'/path.name).read_text())
                for level in (80,90,95):
                    row=R[at+(level,)];n=len(ci);k0=rank(n,level,False);kp=rank(n,level,True)
                    assert int(row['cal_n'])==n and int(row['audit_n'])==len(ai) and int(row['pairs_n'])==len(pairs)
                    q0=exact_or_none(row['marginal_radius_exact']);q=exact_or_none(row['endpoint_radius_exact'])
                    for k,v,label in [(k0,q0,'marginal'),(kp,q,'endpoint')]:
                        assert int(row[label+'_rank'])==k and (v is None)==(k>n)
                        if v is not None:
                            e=abs(float(v)-float(residuals[k-1]));max_q_error=max(max_q_error,e);assert e<1e-9
                    cnt=lambda v:sum(v is None or e<=v for e in residual)
                    assert int(row['marginal_covered'])==cnt(q0) and int(row['endpoint_covered'])==cnt(q)
                    assert (row['all_record_covered']=='True')==(cnt(q)==len(ai))
                    gate='no_finite_radius' if q is None else 'incompatible' if q<lo else 'compatible' if q>=hi else 'unresolved'
                    assert row['full_gate']==gate
                    pair_cov=sum(q is None or abs(a-b)<=2*q for a,b in zip(dp,dy))
                    pair_call=sum(q is not None and abs(a)>2*q for a in dp)
                    pair_ok=sum(q is not None and abs(a)>2*q and a*b>0 for a,b in zip(dp,dy))
                    assert [int(row[k]) for k in ['pair_covered','pair_decisive','pair_correct']]==[pair_cov,pair_call,pair_ok]
                    nrow+=1
                    for j,w in enumerate(windows):
                        qrow=Q[at+(level,j)]
                        assert (qrow['supported']=='True')==w['supported'] and qrow['feature']==w['feature'] and float(qrow['h'])==w['h']
                        if not w['supported']:
                            assert qrow['cp']==qrow['mcsa']=='unsupported'
                        else:
                            p0,p1=dot_exact([w['phi0'],w['phi1']],beta);delta=p1-p0
                            cp='abstain' if q is None or abs(delta)<=2*q else '+' if delta>0 else '-'
                            assert qrow['cp']==cp and float(qrow['nominal_change'])==float(delta)
                            v='no_finite_radius' if q is None else 'incompatible' if q<lo else 'unresolved_gate' if q<hi else None
                            if v is None:
                                loss=w.get('window',w)['loss'];positive=[]
                                for s,e in loss.items():
                                    if e['kind']=='infinite' or F(e['lower_exact'])>q:positive.append('protected_'+('+' if s=='1' else '-'))
                                assert len(positive)<=1
                                v=positive[0] if positive else 'no_strict_sign' if all(e['kind']=='finite' and F(e['upper_exact'])<=q for e in loss.values()) else 'unresolved_sign'
                            assert qrow['mcsa']==v
                        nqueries+=1
                    if level==90 and q0 is not None:
                        yf=np.array([float(e) for e in y]);p0=np.array([float(e) for e in pred]);qf=float(q0)
                        def score(p):return np.mean(2*qf+20*np.maximum(0,abs(yf-p)-qf))
                        baseline=score(p0)
                        for j,feat in enumerate(r['features']):
                            pr=next(e for e in pfi if (e['domain'],int(e['fold']),e['family'],e['feature'])==at+(feat,))
                            rng=np.random.default_rng(180027+1000*r['fold']+101*j);ds=[];cv=[]
                            for rep in range(int(pr['reps'])):
                                xx=X[ai,:-1].copy();xx[:,j]=xx[rng.permutation(len(xx)),j]
                                pp=bfun(xx)@beta;ds.append(score(pp)-baseline);cv.append(np.mean(abs(yf-pp)<=qf))
                            deviations=[abs(float(pr['base_score'])-baseline),abs(float(pr['delta_score_mean'])-np.mean(ds)),abs(float(pr['delta_score_sd'])-np.std(ds,ddof=1)),abs(float(pr['permuted_coverage_mean'])-np.mean(cv))]
                            max_pfi_error=max(max_pfi_error,*deviations);assert max(deviations)<1e-8;npfi+=1
                nfit+=1
    assert nfit==105 and nrow==len(rows)==315 and nqueries==len(queries)==9135 and npfi==len(pfi)==345
    # Independently reconcile all displayed domain summaries.
    s=json.loads((out/'summary.json').read_text())
    for domain,levels in s['domains'].items():
        for level,d in levels.items():
            ff=[x for x in rows if x['domain']==domain and x['level']==level];qq=[x for x in queries if x['domain']==domain and x['level']==level and x['kind']!='reference' and x['supported']=='True']
            assert len(ff)==d['fits'] and len(qq)==d['supported']
            for k in ['cal_n','audit_n','pairs_n','marginal_covered','endpoint_covered','pair_covered','pair_decisive','pair_correct']:
                assert sum(int(x[k]) for x in ff)==d[k]
            assert dict(Counter(x['full_gate'] for x in ff))==d['gates']
            assert sum(q['cp'] in ('+','-') for q in qq)==d['cp_calls'] and sum(q['mcsa'].startswith('protected_') for q in qq)==d['mcsa_calls']
            assert sum(q['cp'] in ('+','-') and q['mcsa'].startswith('protected_') for q in qq)==d['both'] and sum(q['mcsa']=='protected_'+q['cp'] for q in qq)==d['same']
            c=Counter(('decisive' if x['cp'] in ('+','-') else 'abstain')+'|'+x['mcsa'] for x in qq);assert dict(c)==d['cross']
    finite=0
    for x in rows:
        if x['level']=='90':
            n,N=int(x['cal_n']),int(x['audit_n']);finite+=(n+1>=10*N)
        if x['all_record_covered']=='True' and x['endpoint_radius_exact']!='':assert x['full_gate']=='compatible'
    assert finite==s['record_bonferroni_90_finite']
    for domain,vals in s['pfi90'].items():
        for item in vals:
            pp=[float(x['delta_score_mean']) for x in pfi if x['domain']==domain and x['feature']==item['feature']]
            assert len(pp)==item['fits'] and abs(sum(pp)/len(pp)-item['mean_score_change'])<1e-10
    return {'fits':nfit,'fit_levels':nrow,'queries':nqueries,'permutation_features':npfi,'summary_cells':21,'max_calibration_radius_reconstruction_error':max_q_error,'max_audit_basis_reconstruction_error':max_basis_error,'max_pfi_reconstruction_error':max_pfi_error}
if __name__=='__main__':
    result=compare(Path(sys.argv[1]),Path(sys.argv[2]));print(json.dumps(result,indent=2));(Path(sys.argv[2])/'check.json').write_text(json.dumps(result,indent=2)+'\n')
