"""No optimization: replay saved C07 extension evidence and paired prediction metrics."""
import os,sys
for s in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[s]='1'
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/'external_c07'/'extension'),str(HERE.parent/'external_c07'),str(HERE.parent)]
from data import nasa,robot
from robot_raw import raw_robot
from run import flags
from verify import replay
from collections import Counter
import argparse,json
def main(args):
    count=Counter()
    jobs=list(nasa(args.inputs))+list(robot(args.inputs)) if not args.raw_only else []
    if args.raw_only:
        z,man=raw_robot(args.inputs);assert man==json.loads((args.evidence/'robot_raw_manifest.json').read_text());jobs=[z]
    for z in jobs:
        p=args.evidence/(z['name']+'.json');d=json.loads(p.read_text())
        if z['family']=='NASA4':
            assert json.loads(json.dumps({k:z[k] for k in d}))==d
            count['matched_metric_cases']+=1
        else:replay(z,d,flags(z),count)
        print('PASS',z['name'],flush=True)
    print('PASS',json.dumps(dict(count),sort_keys=True))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--evidence',type=Path,required=True);p.add_argument('--raw-only',action='store_true');main(p.parse_args())
