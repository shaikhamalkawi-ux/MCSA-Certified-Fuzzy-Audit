"""C10 targeted sensitivity. Reuses C09 endpoint decisions, never treats rows as independent."""
import sys,os
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'external_c09'))
import model_sensitivity as m9
import numpy as np,json,argparse,hashlib,gc
import prepare,data
from fractions import Fraction as F
from mcsa import Model
from interval_masks import interval_masks
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
EPS='0.05';ETA='0.01'
ALPHAS=['-0.25','0','0.25','0.50','0.75','1','1.25']
VARIANTS={'n2':(2,.001),'n5':(5,.001),'lam0.0001':(3,.0001),'lam0.01':(3,.01)}
BASEFIT=prepare.fit
def subset(z,idx):
    return Model(z['P'],z['Q'][idx],z['b'],z['y'],z['a'][idx],z.get('lam',.001))
m9.subset=subset
def configure(variant):
    if variant in ('w1','linear'):
        m9.set_design(variant);prepare.fit=data.fit=BASEFIT;return .001
    n,lam=VARIANTS[variant]
    def design(x):
        w=-.5*(x[:,2,None]-np.linspace(-1,1,n))**2
        w-=w.max(1)[:,None];w=np.exp(w);w/=w.sum(1)[:,None]
        return (w[:,:,None]*np.column_stack([np.ones(len(x)),x])[:,None,:]).reshape(len(x),-1)
    prepare.design=m9.ORIGINAL if n==3 else design
    def fit(rows):
        x=rows[:,:-1]; y=rows[:,-1]
        s=(x.mean(0),x.std(0),float(y.mean()),float(y.std()))
        assert s[1].min()>0 and s[3]>0
        P,y=prepare.transform(rows,s)
        b=np.linalg.solve(P.T@P/len(P)+lam*np.eye(P.shape[1]),P.T@y/len(P))
        return P,y,b,s
    prepare.fit=data.fit=fit
    return lam
def fp(z):
    h=hashlib.sha256()
    for arr,dtype in [(z['Q'],'<f8'),(z['a'],'<f8'),(z['ix'],'<i8')]:
        for i in range(0,len(arr),32768):h.update(arr[i:i+32768].astype(dtype,copy=False).tobytes())
    return subset(z,z['ix']).fingerprint(),h.hexdigest()
def baseline(z,b):
    f,h=fp(z); assert f==b['fingerprint'] and h==b['Q_hash']
    assert z['tau']==b['tau'] and z['td']==b['td'] and z['training']==b['training'] and z['audit']==b['audit']
    assert z['lens']==b['lens']
    return f,h
def states_monotone(results):
    v=[{'EMPTY':0,'NONEMPTY':1}[x] for x in results if x!='UNRESOLVED']
    assert v==sorted(v),results
def new_gates(z,params,existing=None,replay=None):
    """Params: (label, exact tau, scope). Independently verify proposals or replay."""
    masks={};levels=sorted({q for label,t,scope in params if label not in (existing or {}) for q in (t,t+F(EPS))})
    if replay is None:
        if levels:masks=dict(zip(levels,interval_masks(z,levels)))
        r=np.abs(z['Q']@z['b']-z['a'])
    el={};checks={};ct=Counter();out=[]
    for i,(label,t,scope) in enumerate(params):
        ids=z['ix'] if scope=='grid' else None
        if existing and label in existing:
            g={'state':existing[label]['state'],'proof':'C09_REUSED'}
            if replay is not None:assert replay[i]['gate']==g
        else:
            if replay is None:g=m9.gate(z,EPS,ETA,t,masks[t],masks[t+F(EPS)],ids,el,r)
            else:
                assert replay[i]['label']==label and F(replay[i]['tau_exact'])==t and replay[i]['scope']==scope
                g=replay[i]['gate']
            m9.check_gate(z,g,EPS,ETA,t,ids,checks,ct,independent=True)
        out.append(dict(label=label,tau_exact=str(t),tau=float(t),scope=scope,gate=g))
    return out,dict(ct)
def run_curve(z,b,replay=None):
    f,h=baseline(z,b); t,td=F(z['tau']),F(z['td'])
    old=next(g for g in b['gates'] if F(g['eps'])==F(EPS) and F(g['eta'])==F(ETA))
    params=[(a+'_'+s,max(F(0),t+F(a)*(td-t)),s) for a in ALPHAS for s in ('grid','full')]
    prev={'0_grid':old['sparse'],'0_full':old['full'],'1_full':old['calibrated']}
    gates,c=new_gates(z,params,prev,None if replay is None else replay['gates'])
    for s in ('grid','full'):states_monotone([g['gate']['state'] for g in gates if g['scope']==s])
    for grid,full in zip(gates[::2],gates[1::2]):
        assert not(grid['gate']['state']=='EMPTY' and full['gate']['state']=='NONEMPTY')
    return dict(case=z['name'],rows=len(z['a']),tau=z['tau'],td=z['td'],fingerprint=f,Q_hash=h,gates=gates,verification=c)
def run_variant(z,b,variant,replay=None):
    assert z['lens']==b['lens'] and z['training']==b['training'] and z['audit']==b['audit']
    f,h=fp(z)
    params=[('grid',F(z['tau']),'grid'),('full',F(z['tau']),'full'),('wider',F(z['td']),'full'),('common',F(b['tau']),'full')]
    gates,c=new_gates(z,params,None,None if replay is None else replay['gates'])
    G={g['label']:g['gate']['state'] for g in gates}
    assert not(G['grid']=='EMPTY' and G['full']=='NONEMPTY')
    assert not(G['full']=='NONEMPTY' and G['wider']=='EMPTY')
    return dict(case=z['name'],variant=variant,lam=z['lam'],n_coeff=len(z['b']),rows=len(z['a']),tau=z['tau'],td=z['td'],base_tau=b['tau'],rmse=z['scores']['tsk'],base_rmse=b['scores']['tsk'],fingerprint=f,Q_hash=h,validation=z['validation'],gates=gates,verification=c)
def work_case(name,loader,args):
    b=json.loads((args.base/(name+'__w1.json')).read_text())
    specs=['w1']+list(VARIANTS) if name in m9.REP else ['w1']
    if args.only_curve:specs=['w1']
    if args.only_variants:specs=[v for v in specs if v!='w1']
    for v in specs:
        p=args.out/(name+'__'+v+'.json')
        if p.exists() and not args.verify:continue
        print('START',name,v,flush=True)
        lam=configure(v);z=loader();z['lam']=lam
        old=json.loads(p.read_text()) if args.verify else None
        doc=run_curve(z,b,old) if v=='w1' else run_variant(z,b,v,old)
        if args.verify:
            assert json.loads(json.dumps(doc))==old
        else:
            tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(doc,allow_nan=False,indent=2));tmp.replace(p)
        print('REPLAY' if args.verify else 'PASS',name,v,doc['verification'],flush=True)
        del z,doc;gc.collect()
def small(name,args):work_case(name,lambda:m9.load_case(name,args.root,args.arts_registry),args)
def pamy(args):
    result,ids,counts=m9.pamy8.setup(args.root/'pamy',args.parents,args.segments,True)
    for lab in ('Fast','Slow'):
        if args.pamy_label not in ('Both',lab):continue
        tr=[];tn=[];ad=[];an=[]
        for k,rec in result.pop(lab).items():
            if ids.index(k)%3==2:
                ad.extend(a for _,a in rec);an.extend(s for s,_ in rec)
            else:tr.append(np.vstack([a for _,a in rec]));tn.append(str(k))
        name='PAMY2_'+lab+'_full'
        work_case(name,lambda:data.make(name,'PAMY2',tr,ad,[],tn,an,[],feature='joint0 position increment; current position, velocity, desired agonist and antagonist pressure'),args)
        del tr,ad;gc.collect()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('root','arts-registry','parents','segments','base','out'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--workers',type=int,default=3);p.add_argument('--pamy',action='store_true');p.add_argument('--pamy-label',choices=['Both','Fast','Slow'],default='Both');p.add_argument('--verify',action='store_true');p.add_argument('--only-curve',action='store_true');p.add_argument('--only-variants',action='store_true');p.add_argument('--jobs',nargs='+',default=m9.JOBS)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    if a.pamy:pamy(a)
    else:
        with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(partial(small,args=a),a.jobs))
