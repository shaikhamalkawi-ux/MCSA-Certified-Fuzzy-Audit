"""C09 paired protocol: raw input readers inherited from C08, no model selection."""
import os,sys
for s in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[s]='1'
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'external_c08'),str(HERE.parent/'external_c07'/'extension'),str(HERE.parent/'external_c07'),str(HERE.parent)]
import stage_a as a8, stage_b_arts as arts8, stage_b_arts_rates as rates8, stage_b_pamy as pamy8
import prepare
from data import make
from bounds import F,residual_masks,violation,subset,inverse_exact,integers
from mcsa.core import _Exact,_dyad,_dot,_vec
from mcsa import compatibility_margin,verify_certificate
import numpy as np,pandas as pd,json,hashlib,argparse,gc
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
EPS=['0.01','0.05','0.10']; ETA=['0.001','0.01','0.10']
REP={'FSM200','NanoDrone','F16_SineSw','ARTS_1Hz','PAMY2_Fast_full','PAMY2_Slow_full'}
JOBS=['FSM100','FSM200','FSM300','NanoDrone','F16_FullMSine','F16_SineSw','F16_SpecialOddMSine1','F16_SpecialOddMSine2','F16_SpecialOddMSine3','ARTS_1Hz','ARTS_0.05Hz','ARTS_0.1Hz','ARTS_0.5Hz']
ORIGINAL=prepare.design

def set_design(model):
    if model=='linear':
        prepare.design=lambda x:np.column_stack([np.ones(len(x)),x])
    else:
        width=float(model[1:])
        def basis(x):
            logw=-.5*((x[:,2,None]-np.array([-1.,0.,1.]))/width)**2
            # for sufficiently extreme x the stable implementation avoids underflow;
            # default exact arithmetic must reproduce archived basis, not change it.
            logw-=logw.max(1)[:,None]
            w=np.exp(logw);w/=w.sum(1)[:,None]
            return (w[:,:,None]*np.column_stack([np.ones(len(x)),x])[:,None,:]).reshape(len(x),-1)
        prepare.design=ORIGINAL if width==1 else basis

def ellipsoid(z,eta):
    e=_Exact(subset(z,z['ix'][:1]),F('.05'),F(eta)); p,k=e.P; d=p.shape[1]
    gram=p.T@p
    H=[[F(int(gram[i,j]),(1<<(2*k))*len(p))+(e.lam if i==j else 0) for j in range(d)] for i in range(d)]
    inv=inverse_exact(H)
    assert all(_dot(x,y)==int(i==j) for i,x in enumerate(H) for j,y in enumerate(inv))
    g=[v/2 for v in e.objective_gradient(np.zeros(d))[1]];u=[_dot(x,g) for x in inv]
    return [v-w for v,w in zip(_vec(z['b']),u)],e.eta*e.J+_dot(g,u),inv

def excluded(z,ids,t,el):
    if len(ids)==0:return np.zeros(0,bool)
    center,B,Hinv=el
    M,dM=integers(Hinv);v,dv=integers(center)
    q,k=_dyad(z['Q'][ids]);a,l=_dyad(z['a'][ids]);dq=1<<k;da=1<<l
    res=abs((q@v)*da-a*(dq*dv));dr=dq*dv*da
    quad=((q@M)*q).sum(axis=1)*B.numerator;dquad=dM*dq*dq*B.denominator
    t=F(t);gap=res*t.denominator-dr*t.numerator
    return (gap>0)&(gap*gap*dquad>quad*(dr*t.denominator)**2)

def scoped(z,ids):
    return dict(z,Q=z['Q'][ids],a=z['a'][ids]) if ids is not None else z

def gate(z,eps,eta,t,nom,bad,ids,ell_cache,r):
    # The finite scope is sparse index or full archive. Every row proof stores
    # the actual row index; a subset certificate may prove emptiness anywhere
    # within that scope. A NONEMPTY proposal must pass ALL scope rows.
    scalar=np.flatnonzero(bad) if ids is None else ids[bad[ids]]
    if len(scalar):return dict(state='EMPTY',proof='scalar',row=int(scalar[0]))
    misses=np.flatnonzero(nom) if ids is None else ids[nom[ids]]
    if not len(misses):return dict(state='NONEMPTY',proof='zero')
    if eta not in ell_cache:ell_cache[eta]=ellipsoid(z,eta)
    top=misses[np.argsort(-r[misses],kind='stable')[:64]]
    test=np.union1d(top,z['ix'][nom[z['ix']]] if ids is None else misses)
    # Test a bounded number of candidate rows, rather than assert that all
    # excluded rows are counted. Misses outside this set are handled by exchange.
    if len(test)>512:test=np.union1d(top,test[np.linspace(0,len(test)-1,448,dtype=int)])
    m=excluded(z,test,t,ell_cache[eta])
    if m.any():return dict(state='EMPTY',proof='ellipsoid',row=int(test[np.flatnonzero(m)[0]]))
    scope=z['ix'] if ids is None else ids
    seed=scope[np.linspace(0,len(scope)-1,min(128,len(scope)),dtype=int)]
    where=np.union1d(seed,top[:32])
    qscope=scoped(z,ids)
    for iteration in range(30):
        model=subset(z,where)
        try:
            f=compatibility_margin(model,eps,eta,t);c=f['threshold_certificate']
            assert verify_certificate(model,c)
        except (ArithmeticError,RuntimeError,ValueError) as exc:
            return dict(state='UNRESOLVED',proof='proposal_error',reason=str(exc))
        if f['status']=='EMPTY':return dict(state='EMPTY',proof='subset',where=where.tolist(),cert=c)
        if f['status']!='NONEMPTY':return dict(state='UNRESOLVED',proof='interval',where=where.tolist(),cert=c)
        fail=violation(qscope,c['delta'],eps,t)
        if not fail.any():return dict(state='NONEMPTY',proof='subset',where=where.tolist(),cert=c)
        ix=np.flatnonzero(fail)[:32]
        where=np.union1d(where,ix if ids is None else ids[ix])
    return dict(state='UNRESOLVED',proof='exchange_limit',reason='30 iterations')

def check_gate(z,g,eps,eta,t,ids,cache,count,independent=False):
    state=g['state'];proof=g['proof'];n=len(z['a'])
    def legal(v):
        return np.all((v>=0)&(v<n)) and (ids is None or np.isin(v,ids).all())
    if state=='UNRESOLVED':
        count['unresolved']+=1
        if proof=='interval':
            w=np.array(g['where']);assert legal(w);assert verify_certificate(subset(z,w),g['cert'])
        return
    if proof in ('scalar','ellipsoid'):
        i=np.array([g['row']]);assert legal(i) and state=='EMPTY'
        if proof=='scalar':assert residual_masks(scoped(z,i),[F(t)+F(eps)])[0][0]
        else:
            if eta not in cache:cache[eta]=ellipsoid(z,eta)
            assert excluded(z,i,t,cache[eta])[0]
    elif proof=='zero':
        key=('zero',F(t),ids is None)
        if key not in cache:
            if independent:
                from interval_masks import interval_masks
                mask=interval_masks(scoped(z,ids),[F(t)])[0]
            else:mask=residual_masks(scoped(z,ids),[F(t)])[0]
            cache[key]=bool(mask.any())
        assert state=='NONEMPTY' and not cache[key]
    else:
        assert proof=='subset'
        w=np.array(g['where']);assert legal(w) and len(set(w))==len(w)
        m=subset(z,w);c=g['cert']
        assert c['kind']=='threshold' and c['tau'] is None and c['j'] is None
        assert F(c['epsilon'])==F(eps) and F(c['eta'])==F(eta) and verify_certificate(m,c)
        if state=='EMPTY':assert F(c['lower_exact'])>F(t)
        else:
            assert state=='NONEMPTY' and F(c['upper_exact'])<=F(t)
            # Independent full-scope check, including exact training objective.
            assert not violation(scoped(z,ids),c['delta'],eps,t).any()
    count['verified']+=1;count[proof]+=1

def audit(z,model,base,eta_values=False,use_intervals=False):
    t,td=F(z['tau']),F(z['td']);assert t<=td
    assert z['name']==base['name'] and z['lens']==base['lens'] and z['training']==base['training'] and z['audit']==base['audit'] and z['test']==base['test']
    assert len(z['ix'])==sum(128 for _ in z['lens'])
    if model=='linear':assert abs(z['scores']['tsk']-base['scores']['linear'])<1e-10
    if model=='w1':
        assert abs(z['scores']['tsk']-base['scores']['tsk'])<1e-10 and z['tau']==base['tau'] and z['td']==base['td']
    r=abs(z['Q']@z['b']-z['a'])
    levels=[v+F(e) for v in [t,td] for e in ['0']+EPS]
    if use_intervals:
        from interval_masks import interval_masks
        masks=interval_masks(z,levels)
    else:masks=residual_masks(z,levels)
    cache={};checks={};out=[]
    params=[(e,'0.01') for e in EPS]
    if eta_values:params.extend([('0.05',e) for e in ETA if e!='0.01'])
    counts=Counter()
    for eps,eta in params:
        k=EPS.index(eps)+1
        q={}
        for key,env,off,idx in [('sparse',t,0,z['ix']),('full',t,0,None),('calibrated',td,4,None)]:
            g=gate(z,eps,eta,env,masks[off],masks[off+k],idx,cache,r)
            check_gate(z,g,eps,eta,env,idx,checks,counts)
            q[key]=g
        assert not(q['sparse']['state']=='EMPTY' and q['full']['state']=='NONEMPTY')
        assert not(q['full']['state']=='NONEMPTY' and q['calibrated']['state']=='EMPTY')
        if model=='w1' and eta=='0.01':
            b=next(x for x in base['gates'] if F(x['eps'])==F(eps))
            assert all(q[k]['state']==b[k]['state'] for k in q),(z['name'],eps,q,b)
        out.append(dict(eps=eps,eta=eta,**q))
        print('GATES',z['name'],model,eps,eta,*(q[k]['state'] for k in ('sparse','full','calibrated')),flush=True)
    for key in ('sparse','full','calibrated'):
        for seq in ([x[key]['state'] for x in out if x['eta']=='0.01'],[next(x[key]['state'] for x in out if x['eps']=='0.05' and x['eta']==e) for e in ETA] if eta_values else []):
            s=[x=='NONEMPTY' for x in seq if x!='UNRESOLVED'];assert s==sorted(s)
    h=hashlib.sha256()
    for arr,dtype in [(z['Q'],'<f8'),(z['a'],'<f8'),(z['ix'],'<i8')]:
        for i in range(0,len(arr),32768):h.update(arr[i:i+32768].astype(dtype,copy=False).tobytes())
    if model=='w1':assert h.hexdigest()==base['Q_hash']
    return dict(case=z['name'],model=model,family=z['family'],rows=len(z['a']),strata=len(z['lens']),train_rows=len(z['P']),n_coeff=len(z['b']),tau=z['tau'],td=z['td'],scores=z['scores'],validation=z['validation'],training=z['training'],audit=z['audit'],lens=z['lens'],fingerprint=subset(z,z['ix']).fingerprint(),Q_hash=h.hexdigest(),gates=out,verification=dict(counts))

def load_case(name,root,registry):
    if name.startswith('FSM'):return a8.a1(root,int(name[3:]))
    if name=='NanoDrone':return a8.nano(root)
    if name.startswith('F16_'):
        kind=name[4:]
        if kind.startswith('SpecialOddMSine'):return a8.f16(root,'SpecialOddMSine',int(kind[-1]))
        return a8.f16(root,kind)
    rate=name[5:-2]
    if rate=='1':return arts8.arts(root/'arts'/'56H2B_MEASUREMENT_FILES_036.zip',registry)
    return rates8.arts(root/'arts',registry,rate)

def model_list(name,all_models=False):return ['linear','w0.5','w2','w1'] if name in REP or all_models else ['linear']
def replay_saved(z,doc,model,base):
    assert doc['model']==model and doc['case']==z['name']==base['name']
    assert doc['lens']==z['lens']==base['lens'] and doc['training']==z['training']==base['training'] and doc['audit']==z['audit']==base['audit']
    assert doc['tau']==z['tau'] and doc['td']==z['td'] and doc['rows']==len(z['a']) and doc['train_rows']==len(z['P'])
    assert json.loads(json.dumps(z['scores']))==doc['scores'] and json.loads(json.dumps(z['validation']))==doc['validation']
    assert subset(z,z['ix']).fingerprint()==doc['fingerprint']
    h=hashlib.sha256()
    for arr,dtype in [(z['Q'],'<f8'),(z['a'],'<f8'),(z['ix'],'<i8')]:
        for i in range(0,len(arr),32768):h.update(arr[i:i+32768].astype(dtype,copy=False).tobytes())
    assert h.hexdigest()==doc['Q_hash']
    expected=[(e,'0.01') for e in EPS]+([('0.05',e) for e in ETA if e!='0.01'] if model=='w1' else [])
    assert [(g['eps'],g['eta']) for g in doc['gates']]==expected
    cache={};count=Counter()
    for g in doc['gates']:
        for key,t,ids in [('sparse',z['tau'],z['ix']),('full',z['tau'],None),('calibrated',z['td'],None)]:
            check_gate(z,g[key],g['eps'],g['eta'],F(t),ids,cache,count,independent=True)
        assert not(g['sparse']['state']=='EMPTY' and g['full']['state']=='NONEMPTY')
        assert not(g['full']['state']=='NONEMPTY' and g['calibrated']['state']=='EMPTY')
    assert dict(count)==doc['verification']
    return dict(count)

def run_one(name,args,loader):
    base=json.loads((args.base/(name+'.json')).read_text())
    for model in model_list(name,args.all_models):
        path=args.out/(name+'__'+model+'.json')
        if args.verify:
            assert path.exists(),path
            set_design(model); z=loader()
            doc=json.loads(path.read_text());ct=replay_saved(z,doc,model,base)
            print('REPLAY PASS',name,model,ct,flush=True);del z,doc;gc.collect();continue
        if path.exists():continue
        print('START',name,model,flush=True)
        set_design(model); z=loader()
        doc=audit(z,model,base,model=='w1',args.interval);tmp=path.with_suffix('.'+str(os.getpid())+'.tmp');tmp.write_text(json.dumps(doc,allow_nan=False,indent=2));tmp.replace(path)
        print('PASS',name,model,doc['verification'],flush=True);del z,doc;gc.collect()
def run_small(name,args):
    run_one(name,args,lambda:load_case(name,args.root,args.arts_registry))
def pamy(args):
    result,ids,counts=pamy8.setup(args.root/'pamy',args.parents,args.segments,True)
    if args.pamy_label!='Both':result.pop('Slow' if args.pamy_label=='Fast' else 'Fast')
    for label in (['Fast','Slow'] if args.pamy_label=='Both' else [args.pamy_label]):
        name='PAMY2_'+label+'_full'
        tr=[];tn=[];ad=[];an=[]
        for k,rec in result.pop(label).items():
            if ids.index(k)%3==2:
                ad.extend(a for _,a in rec);an.extend(s for s,_ in rec)
            else:tr.append(np.vstack([a for _,a in rec]));tn.append(str(k))
        run_one(name,args,lambda:make(name,'PAMY2',tr,ad,[],tn,an,[],feature='joint0 position increment; current position, velocity, desired agonist and antagonist pressure'))
        del tr,ad;gc.collect()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--arts-registry',type=Path,required=True);p.add_argument('--parents',type=Path,required=True);p.add_argument('--segments',type=Path,required=True);p.add_argument('--base',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--pamy',action='store_true');p.add_argument('--pamy-label',choices=['Both','Fast','Slow'],default='Both');p.add_argument('--interval',action='store_true');p.add_argument('--all-models',action='store_true');p.add_argument('--verify',action='store_true');p.add_argument('--jobs',nargs='+',default=JOBS);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    if a.pamy:pamy(a)
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(partial(run_small,args=a),a.jobs))
