"""Paired expansion of measurement-conditioned sign audits. Do not run with -O."""
from prepare import *
from bounds import *
import argparse,sys
from mcsa import compatibility_margin,audit_sign,verify_certificate
from mcsa.core import _Exact
from concurrent.futures import ProcessPoolExecutor
EPS=['0.01','0.05','0.10']
FAMS=['NASA','EMPS','DaRUS','Lyon','Silverbox']
def flags(z):
    t,td=F(z['tau']),F(z['td'])
    masks=residual_masks(z,[u+F(e) for u in [t,td] for e in ['0']+EPS])
    return masks+projected(z,np.flatnonzero(masks[0]),[t,td])
def mark(z,ix):
    return subset(z,np.asarray(ix,int))
def decide(z,eps,t,miss,bad,small=False):
    ix=z['ix']
    if (bad[ix] if small else bad).any():return {'state':'EMPTY','proof':'row'}
    if not (miss[ix] if small else miss).any():return {'state':'NONEMPTY','proof':'zero'}
    where=ix.copy()
    if not small:
        r=abs(z['Q']@z['b']-z['a'])
        where=np.union1d(ix,np.argsort(-r)[:32])
    for _ in range(30):
        m=mark(z,where)
        f=compatibility_margin(m,eps,'.01',t);c=f['threshold_certificate']
        assert verify_certificate(m,c)
        result=dict(state=f['status'],proof='subset',where=where.tolist(),cert=c)
        if f['status']!='NONEMPTY' or small:return result
        d=np.asarray(c['delta']);fail=violation(z,d,eps,t)
        if not fail.any():return result
        assert not fail[where].any()
        where=np.union1d(where,np.flatnonzero(fail)[:32])
    raise ArithmeticError('no verified gate')
def alt_witness(z,eps,t,bad,miss,gate,small):
    """Seek a witness on the complement of excluded rows. Return only checked proposals."""
    if gate['state']!='EMPTY' or not (miss&~bad).any():return None,None
    where=np.flatnonzero(~bad)
    if not len(where):return None,None
    seed=z['ix'][~bad[z['ix']]]
    vals=abs(z['Q']@z['b']-z['a'])
    indices=np.union1d(seed,where[np.argsort(-vals[where])[:32]])
    candidates=[]
    if small['state']=='NONEMPTY' and small['proof']=='subset':candidates.append(np.asarray(small['cert']['delta']))
    for _ in range(4):
        f=compatibility_margin(mark(z,indices),eps,'.01',t)
        d=np.asarray(f['threshold_certificate']['delta'])
        candidates.append(d)
        if f['status']=='EMPTY':break
        v=violation(z,d,eps,t)&~bad
        if not v.any():break
        indices=np.union1d(indices,np.flatnonzero(v)[:32])
    best=miss;winner=None
    for d in candidates:
        e=_Exact(mark(z,z['ix'][:1]),eps,'.01')
        p,_,J,_=e.values(d)
        assert p<=F(eps) and J<=e.cap
        v=violation(z,d,eps,t)
        assert not (bad&~v).any()
        if v.sum()<best.sum():winner=d;best=v
    return (None,None) if winner is None else (winner.tolist(),best)
def sign_audit(z,sm,full,smallF):
    eps='0.05';t=F(z['tau']);m=mark(z,z['ix']);out=[]
    bs=z['b'];d0=np.zeros(len(bs)) if full['proof']=='zero' else np.array(full.get('cert',{}).get('delta',[]))
    for j in range(len(bs)):
        if j%(len(bs)//3)==0:continue
        r={'j':j}
        if sm['state']=='EMPTY':
            r.update(sparse='WITHHELD',full='WITHHELD');out.append(r);continue
        v=audit_sign(m,eps,'.01',j,t,feasibility=smallF)
        r.update(sparse=v['status'],cert=v['certificate'])
        if full['state']=='EMPTY':r.update(full='WITHHELD')
        elif full['state']!='NONEMPTY':r.update(full='UNRESOLVED')
        elif v['status']=='PROTECTED':r.update(full='PROTECTED',method='inherit')
        else:
            idx=z['ix'];c=v['certificate'];r.update(full='UNRESOLVED')
            for _ in range(15):
                d=np.asarray(c['delta']);coef=1 if bs[j]>0 else -1
                if F(c['lower_exact'])>0:
                    r.update(full='PROTECTED',method='bound',where=idx.tolist(),expanded=c);break
                if F(c['upper_exact'])> -F('.001')*abs(F(bs[j])):break
                # Contract only as needed towards a verified full-set member.
                fail=violation(z,d,eps,t)
                if fail.any():
                    q=z['Q'];a=z['a'];u=q@d0;v0=q@d;r0=q@bs-a
                    alpha=1.
                    for l,h in [(float(eps)-u,v0-u),(float(eps)+u,u-v0),(float(t)-r0-u,v0-u),(float(t)+r0+u,u-v0)]:
                        active=h>0
                        if active.any():alpha=min(alpha,float((l[active]/h[active]).min()))
                    alt=d0+max(0.,alpha*(1-1e-7))*(d-d0)
                    if coef*(F(bs[j])+F(alt[j]))<=-F('.001')*abs(F(bs[j])) and _Exact(m,eps,'.01').accept(alt,t) and not violation(z,alt,eps,t).any():
                        r.update(full='REVERSIBLE',method='witness',delta=alt.tolist());break
                else:
                    r.update(full='REVERSIBLE',method='witness',delta=d.tolist());break
                added=np.flatnonzero(fail)
                idx=np.union1d(idx,added[grid(len(added),min(32,len(added)))])
                mm=mark(z,idx)
                ff=compatibility_margin(mm,eps,'.01',t)
                assert ff['status']=='NONEMPTY'
                c=audit_sign(mm,eps,'.01',j,t,feasibility=ff)['certificate']
        out.append(r)
    return out
def fold(z,masks):
    a={k:z[k] for k in ['family','name','tau','td','validation','training','audit','test','lens','sd','archive','error']}
    a['fingerprint']=subset(z,z['ix']).fingerprint()
    a['Q_hash']=hashlib.sha256(z['Q'].astype('<f8',copy=False).tobytes()+z['a'].astype('<f8',copy=False).tobytes()+z['ix'].astype('<i8',copy=False).tobytes()).hexdigest()
    if 'scores' in z:a['scores']=z['scores']
    a['gates']=[];t=F(z['tau']);td=F(z['td'])
    for i,eps in enumerate(EPS):
        bad=masks[i+1]|masks[8];bad2=masks[i+5]|masks[9]
        small=decide(z,eps,t,masks[0],bad,True)
        full=decide(z,eps,t,masks[0],bad)
        cal=decide(z,eps,td,masks[4],bad2)
        if any(r['state']=='UNRESOLVED' for r in (small,full,cal)):raise ArithmeticError('uncertain gate')
        assert not (small['state']=='EMPTY' and full['state']=='NONEMPTY')
        assert not (full['state']=='NONEMPTY' and cal['state']=='EMPTY')
        alt,v=alt_witness(z,eps,t,bad,masks[0],full,small)
        ds=distribution(z,masks[0],bad,full['state'],v)
        a['gates'].append(dict(eps=eps,sparse=small,full=full,calibrated=cal,alt=alt,stats=ds,scalar=int(masks[i+1].sum()),ellipsoid=int(masks[8].sum()),calibrated_bad=int(bad2.sum()),calibrated_miss=int(masks[4].sum()),grid_miss=int(masks[0][z['ix']].sum())))
        print(z['name'],eps,small['state'],full['state'],cal['state'],sum(ds['mandatory']['k']),sum(ds['nominal']['k']),ds['s95'],flush=True)
        if eps=='0.05':
            f=None if small['state']=='EMPTY' else compatibility_margin(mark(z,z['ix']),eps,'.01',t)
            a['signs']=sign_audit(z,small,full,f)
    return a
def run(args):
    family,root,out=args
    for z in tasks(root,family):
        obj=fold(z,flags(z));(out/(z['name']+'.json')).write_text(json.dumps(obj,allow_nan=False,indent=2))
        print('finished',z['name'],flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--family',choices=FAMS,nargs='+',default=FAMS);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:list(ex.map(run,[(f,a.inputs,a.out) for f in a.family]))

