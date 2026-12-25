from prepare import *
from bounds import *
from run import flags
from mcsa import compatibility_margin,verify_certificate
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import sys
from collections import Counter
def sample(z,rng,kind):
    a=[];off=0
    for n in z['lens']:
        v=rng.choice(n,128,replace=False) if kind=='random' else (grid(n)+rng.integers(n))%n
        a.extend((np.sort(v)+off).tolist());off+=n
    return np.array(a,dtype=int)
def work(arg):
    z,ev,out=arg;name=z['name'];doc=json.loads((ev/(name+'.json')).read_text())
    eps=F('.05');tau=F(z['tau']);g=doc['gates'][1]
    masks=flags(z);bad=masks[2]|masks[8];nom=masks[0]
    # Full feasibility witnessed and verified separately in replay; use monotonicity.
    all_feasible=g['full']['state']=='NONEMPTY'
    seed=int.from_bytes(hashlib.sha256(('c07_repeat_'+name).encode()).digest()[:8],'little')
    rng=np.random.default_rng(seed)
    entries=[]
    for kind in ['random','shift']:
        for j in range(12):
            ix=sample(z,rng,kind)
            rec=dict(design=kind,replicate=j,rows=ix.tolist())
            if all_feasible:st,proof='NONEMPTY','full witness by inclusion'
            elif bad[ix].any():st,proof='EMPTY','mandatory row'
            elif not nom[ix].any():st,proof='NONEMPTY','nominal witness'
            else:
                m=subset(z,ix);f=compatibility_margin(m,eps,'.01',tau);c=f['threshold_certificate'];assert verify_certificate(m,c)
                st,proof=f['status'],'threshold certificate';rec['certificate']=c
            rec.update(state=st,proof=proof);entries.append(rec)
    stats={kind:dict(Counter(r['state'] for r in entries if r['design']==kind)) for kind in ['random','shift']}
    (out/(name+'.json')).write_text(json.dumps(dict(fold=name,seed=seed,stats=stats,entries=entries),indent=2))
    print(name,stats,flush=True)
if __name__=='__main__':
    root=Path(sys.argv[1]);ev=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(exist_ok=True,parents=True)
    def jobs():
        for fam in ['NASA','EMPS','DaRUS','Lyon','Silverbox']:
            for z in tasks(root,fam):yield z,ev,out
    from concurrent.futures import wait,FIRST_COMPLETED
    with ProcessPoolExecutor(max_workers=3) as ex:
        pending=set()
        for j in jobs():
            pending.add(ex.submit(work,j))
            if len(pending)>=3:
                done,pending=wait(pending,return_when=FIRST_COMPLETED)
                for f in done:f.result()
        for f in pending:f.result()

