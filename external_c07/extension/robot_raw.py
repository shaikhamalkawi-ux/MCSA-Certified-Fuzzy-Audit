"""High-frequency robot replication. Requires extracted official RAR."""
from data import *
from run import fold,flags
from verify import replay
from collections import Counter
import sys
def raw_robot(root):
    folder=root/'robot'/'raw'/'raw_data';files=sorted(folder.glob('recording_*.mat'))
    assert len(files)==12 and files[-1].name=='recording_2021_12_15_22H_58M.mat'
    groups=[];man=[]
    for p in files:
        d=loadmat(p,simplify_cells=True,variable_names=['recording_ok','time','q_se_meas','qd_se_meas','tau_meas'])
        assert d['recording_ok']==1
        t=d['time'].ravel();h=np.diff(t)
        assert np.isfinite(t).all() and (h>0).all() and abs(np.median(h)-.004)<1e-4
        q=d['q_se_meas'][0];v=d['qd_se_meas'][0];y=d['tau_meas'][0]
        rows=np.column_stack([q[1:],v[1:],np.diff(v)/h,y[1:]])
        good=np.isfinite(rows).all(1)
        groups.append(rows[good])
        man.append(dict(file=p.name,native=len(t),eligible=int(good.sum()),boundary_drop=1,nonfinite=int((~good).sum()),median_dt=float(np.median(h)),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    # Same official raw file separation: last lexicographic file held out; no data-driven selection.
    z=make('RH0','Robot250Hz',groups[:-1],list(np.array_split(groups[-1],6)),[],[v.name for v in files[:-1]],['test segment '+str(k) for k in range(6)],[],feature='joint 1 secondary encoder position/velocity, backward acceleration, same-row torque')
    return z,man
if __name__=='__main__':
    z,man=raw_robot(Path(sys.argv[1]));path=Path(sys.argv[2]);path.mkdir(exist_ok=True,parents=True)
    (path/'robot_raw_manifest.json').write_text(json.dumps(man,indent=2))
    a=json.loads(json.dumps(fold(z,flags(z))));n=Counter();replay(z,a,flags(z),n)
    a['verification']=dict(n);(path/'RH0.json').write_text(json.dumps(a,indent=2));print('PASS',z['name'],dict(n),'scores',z['scores'],flush=True)

