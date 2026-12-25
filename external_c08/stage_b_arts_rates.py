"""Secondary rate extension: fixed design across four rates."""
from stage_a import *
from zipfile import ZipFile

def arts(root,inventory,rate):
    d=pd.read_csv(inventory)
    a={};names={}
    for tension in [20,22,25,35,70,80]:
        name=f'{rate}Hz{tension}lbtension.json'
        r=d[d.name==name];assert len(r)==1 and 'data/dataset-1/characterization datasets/' in r.source_lineage.iloc[0]
        archive,member=r.source_delivery_location.iloc[0].split('::')
        with ZipFile(root/archive) as zz:raw=zz.read(member)
        assert hashlib.sha256(raw).hexdigest()==r.source_sha256.iloc[0]
        doc=json.loads(raw);data=np.array(doc['data'],float);dt=doc['dt']
        assert np.isclose(doc['sampling freq']*dt,1) and data.shape[1]==6 and len(data)>128 and np.isfinite(data).all() and np.allclose(np.diff(data[:,0]),dt,rtol=1e-5,atol=1e-9)
        a[tension]=np.column_stack([data[1:-1,1],np.diff(data[:-1,1])/dt,data[1:-1,2],data[1:-1,4:6],data[2:,2]])
        names[tension]=name
    tr=[20,25,70];ad=[22,35,80]
    z=make(f'ARTS_{rate}Hz','ARTS',[a[t] for t in tr],[a[t] for t in ad],[],[names[t] for t in tr],[names[t] for t in ad],[],feature='friction force next; lag displacement, backward velocity, lag friction and both actuator forces')
    z['scores']['persistence']=float(np.sqrt(np.mean(np.concatenate([((a[t][:,-1]-a[t][:,2])/z['sd'])**2 for t in ad]))))
    return z

def work(rate,root,inventory,out):
    z=arts(root,inventory,rate);print('FROZEN',z['name'],len(z['a']),z['scores'],flush=True)
    m=flags(z);doc=json.loads(json.dumps(fold(z,m),allow_nan=False));c=Counter();replay(z,doc,m,c);doc['verification']=dict(c);doc['temporal_sampling']=compare(z,m,doc)
    (out/(z['name']+'.json')).write_text(json.dumps(doc,indent=2,allow_nan=False));print('PASS',z['name'],dict(c),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--registry',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=2) as ex:list(ex.map(partial(work,root=a.root,inventory=a.registry,out=a.out),['0.05','0.1','0.5']))
