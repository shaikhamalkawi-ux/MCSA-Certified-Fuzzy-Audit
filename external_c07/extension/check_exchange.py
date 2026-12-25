"""Replay exchange bounds; compress dual to the actual supporting audit row indices."""
from prepare import *
from bounds import subset,violation
from mcsa import verify_certificate
from mcsa.core import _Exact
from fractions import Fraction as F
from data import nasa,robot
import sys
def compress(z,row):
    ids=np.array(row['dual']['rows']);c=row['dual']['cert'];m=subset(z,ids)
    assert verify_certificate(m,c)
    n=m.n;s=m.m;ep=_Exact(m,'.05','.01')
    # The first 2n constraints are training only. Each of the four
    # audit blocks has s rows. Include a maximizer for the residual bound.
    keep={max(range(s),key=lambda j:abs(ep.rf[j]))}
    for k,w in c['dual']['mu']:
        if k>=2*n:keep.add((k-2*n)%s)
    ix=np.array(sorted(keep),int);pos={j:k for k,j in enumerate(ix.tolist())}
    mm=subset(z,ids[ix]);orig=c['dual']['mu']
    def index(k):
        if k<2*n:return k
        q,j=divmod(k-2*n,s);return 2*n+q*len(ix)+pos[j]
    cc={**c,'model_sha256':mm.fingerprint(),'dual':{**c['dual'],'mu':[[index(k),w] for k,w in orig]}}
    # The full old upper in a threshold certificate was the restricted max.
    # Adding its exact maximizer for the old witness ensures upper preserved.
    from mcsa.core import _dyad,_add,_mul,_fvec
    v=_fvec(_add(ep.rq,_mul(ep.Q,_dyad(c['delta']))))
    j=max(range(s),key=lambda j:abs(v[j]))
    if j not in keep:
        keep.add(j);ix=np.array(sorted(keep));pos={j:k for k,j in enumerate(ix.tolist())}
        mm=subset(z,ids[ix]);cc={**c,'model_sha256':mm.fingerprint(),'dual':{**c['dual'],'mu':[[index(k),w] for k,w in orig]}}
    assert verify_certificate(mm,cc)
    return {'rows':ids[ix].tolist(),'certificate':cc}
def validate(z,row):
    eps=F('.05');l,u=F(row['best_lower']),F(row['best_upper']);tau=F(z['tau'])
    assert row['fold']==z['name'] and row['n']==len(z['a'])
    assert l<=u and row['status']==('EMPTY' if l>tau else 'NONEMPTY' if u<=tau else 'UNRESOLVED')
    s=compress(z,row)
    assert F(s['certificate']['lower_exact'])==l
    d=np.array(row['delta']);e=_Exact(subset(z,z['ix'][:1]),eps,'.01')
    p,_,J,_=e.values(d);assert p<=eps and J<=e.cap and not violation(z,d,eps,u).any()
    return s
if __name__=='__main__':
    root=Path(sys.argv[1]);results=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(exist_ok=True,parents=True)
    def jobs():
        for family in ['NASA','EMPS','Silverbox','DaRUS','Lyon']:yield from tasks(root,family)
        for z in nasa(root):
            if z['family']=='NASA5':yield z
        yield from robot(root)
        from robot_raw import raw_robot
        if (root/"robot"/"raw"/"raw_data").is_dir(): yield raw_robot(root)[0]
    for z in jobs():
        name=z['name'];path=results/('exchange_'+name+'.json')
        if not path.exists():continue
        row=json.loads(path.read_text());s=validate(z,row)
        (out/(name+'.json')).write_text(json.dumps(s,indent=2))
        print('PASS',name,'support rows',len(s['rows']),flush=True)

