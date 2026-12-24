"""Replay stored decisions without optimizing. Assertions must be enabled."""
from run import *
from mcsa.core import _Exact
from portfolio import check as check_portfolio
from collections import Counter
def gate(z,entry,e,t,nom,bad,small,count):
    ix=z['ix']
    kind=entry['proof']
    if kind=='row':
        assert (bad[ix] if small else bad).any()
        expected='EMPTY'
    elif kind=='zero':
        assert not (nom[ix] if small else nom).any()
        expected='NONEMPTY'
    else:
        assert kind=='subset'
        where=np.array(entry['where'],int)
        assert np.all(where>=0) and np.all(where<len(nom)) and len(set(where))==len(where)
        if small:assert np.array_equal(where,ix)
        c=entry['cert'];m=subset(z,where)
        assert c['kind']=='threshold' and c['tau'] is None and c['j'] is None and F(c['epsilon'])==e and F(c['eta'])==F('.01')
        assert verify_certificate(m,c);count['threshold']+=1
        if F(c['lower_exact'])>t:expected='EMPTY'
        else:
            assert F(c['upper_exact'])<=t;expected='NONEMPTY'
            if not small:assert not violation(z,c['delta'],e,t).any()
    assert expected==entry['state']
    count['decisions']+=1
    return expected
def sign_record(z,m,c,j,t,count):
    assert c['kind']=='sign' and F(c['tau'])==t and c['j']==j and F(c['epsilon'])==F('.05') and F(c['eta'])==F('.01')
    assert verify_certificate(m,c);count['sign_certificate']+=1
    return 'PROTECTED' if F(c['lower_exact'])>0 else 'REVERSIBLE' if F(c['upper_exact'])<= -F('.001')*abs(F(z['b'][j])) else 'UNRESOLVED'
def signs(z,doc,count):
    m=subset(z,z['ix']);e=_Exact(m,'.05','.01');t=F(z['tau']);g=doc['gates'][1]
    cols=[j for j in range(m.p) if j%(m.p//3)]
    assert [item['j'] for item in doc['signs']]==cols
    for row in doc['signs']:
        j=row['j']
        s='WITHHELD' if g['sparse']['state']=='EMPTY' else sign_record(z,m,row['cert'],j,t,count)
        assert s==row['sparse']
        if g['full']['state']=='EMPTY':f='WITHHELD'
        elif row.get('method')=='inherit':
            assert s=='PROTECTED';f='PROTECTED'
        elif row.get('method')=='witness':
            delta=np.array(row['delta'])
            assert delta.shape==(m.p,) and np.isfinite(delta).all() and e.accept(delta,t)
            beta=F(m.beta[j]);assert (1 if beta>0 else -1)*(beta+F(delta[j]))<= -F('.001')*abs(beta)
            assert not violation(z,delta,F('.05'),t).any()
            f='REVERSIBLE';count['expanded_reversals']+=1
        elif row.get('method')=='bound':
            ids=np.array(row['where']);assert np.all((ids>=0)&(ids<len(z['a'])))
            f=sign_record(z,subset(z,ids),row['expanded'],j,t,count);assert f=='PROTECTED'
        else:f='UNRESOLVED'
        assert f==row['full'];count['paired_signs']+=1
def replay(z,doc,masks,count):
    for key in ['name','family','archive','training','test','audit','lens','tau','td','sd','error','validation','scores']:
        assert json.loads(json.dumps(z.get(key)))==doc.get(key),key
    assert sum(z['lens'])==len(z['a']) and len(set(z['ix']))==len(z['ix'])==128*len(z['lens'])
    assert subset(z,z['ix']).fingerprint()==doc['fingerprint']
    assert doc['Q_hash']==hashlib.sha256(z['Q'].astype('<f8',copy=False).tobytes()+z['a'].astype('<f8',copy=False).tobytes()+z['ix'].astype('<i8',copy=False).tobytes()).hexdigest()
    assert [g['eps'] for g in doc['gates']]==EPS
    t,td=F(z['tau']),F(z['td']);assert td>=t
    for i,g in enumerate(doc['gates']):
        e=F(EPS[i]);bad=masks[i+1]|masks[8];bc=masks[i+5]|masks[9]
        assert not (masks[8]&~masks[0]).any() and not (masks[9]&~masks[4]).any()
        assert [g[k] for k in ['grid_miss','scalar','ellipsoid','calibrated_bad','calibrated_miss']]==[int(masks[0][z['ix']].sum()),int(masks[i+1].sum()),int(masks[8].sum()),int(bc.sum()),int(masks[4].sum())]
        s=gate(z,g['sparse'],e,t,masks[0],bad,True,count)
        f=gate(z,g['full'],e,t,masks[0],bad,False,count)
        c=gate(z,g['calibrated'],e,td,masks[4],bc,False,count)
        if f=='NONEMPTY':assert s==c=='NONEMPTY'
        v=None
        if g['alt'] is not None:
            d=np.asarray(g['alt']);assert d.shape==z['b'].shape and np.isfinite(d).all()
            ex=_Exact(subset(z,z['ix'][:1]),e,'.01');p,_,cost,_=ex.values(d)
            assert p<=e and cost<=ex.cap
            v=violation(z,d,e,t)
        ds=distribution(z,masks[0],bad,f,v)
        assert ds==g['stats']
        for k in ['mandatory','nominal','alternative']:
            p=ds[k]
            if p is None:continue
            # Check the phase denominator with a second algorithm using integer bit rotations.
            for ns,m0,free in zip(z['lens'],np.split({'mandatory':bad,'nominal':masks[0],'alternative':v}[k],np.cumsum(z['lens'])[:-1]),p['free']):
                bits=int.from_bytes(np.packbits(m0,bitorder='little').tobytes(),'little')
                hits=0;mask=(1<<ns)-1
                for j in grid(ns).tolist():hits|=(bits>>j)|((bits<<(ns-j))&mask)
                assert ns-hits.bit_count()==free
        count['design_cases']+=1
    for kind in ['sparse','full','calibrated']:
        states=[int(x[kind]['state']=='NONEMPTY') for x in doc['gates']]
        assert sorted(states)==states
    signs(z,doc,count);count['rows']+=len(z['a']);count['grids']+=len(z['ix']);count['rotations']+=1
def check_family(args):
    fam,root,out=args;count=Counter()
    for z in tasks(root,fam):
        doc=json.loads((out/(z['name']+'.json')).read_text())
        replay(z,doc,flags(z),count)
        if fam=='Silverbox':
            d=json.loads((out/('portfolio_'+z['name']+'.json')).read_text())
            assert check_portfolio(z,doc['gates'][1],d)==d['result']
            count['portfolio_candidates']+=len(d['candidates'])
        print('PASS',z['name'],flush=True)
    return count
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    parser=argparse.ArgumentParser()
    parser.add_argument('--inputs',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=2);parser.add_argument('--family',choices=FAMS,nargs='+',default=FAMS)
    a=parser.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        n=sum(ex.map(check_family,[(f,a.inputs,a.out) for f in a.family]),Counter())
    if set(a.family)==set(FAMS):
        assert [n[k] for k in ('rows','rotations','decisions','paired_signs','design_cases')]==[2846045,22,198,216,66]
    print('PASS',json.dumps(dict(n),sort_keys=True))

