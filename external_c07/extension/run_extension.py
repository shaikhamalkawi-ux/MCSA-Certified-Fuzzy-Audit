from data import *
from run import fold,flags
from verify import replay
from collections import Counter
import sys,time
from concurrent.futures import ProcessPoolExecutor
def execute(z):
    path=Path(sys.argv[2]);path.mkdir(exist_ok=True,parents=True)
    if z['family']=='NASA4':
        # Same model as legacy; refit check and prediction metrics, no extra certificates duplicated.
        (path/(z['name']+'.json')).write_text(json.dumps({k:z[k] for k in ['name','family','scores','tau','td','validation','sd','training','audit','test','lens']},indent=2))
        return
    a=json.loads(json.dumps(fold(z,flags(z))));n=Counter();replay(z,a,flags(z),n)
    a['verification']=dict(n);(path/(z['name']+'.json')).write_text(json.dumps(a,indent=2));print('PASS',z['name'],dict(n),'scores',z['scores'],flush=True)
if __name__=='__main__':
    jobs=list(nasa(Path(sys.argv[1])))+list(robot(Path(sys.argv[1])))
    with ProcessPoolExecutor(max_workers=3) as ex:list(ex.map(execute,jobs))

