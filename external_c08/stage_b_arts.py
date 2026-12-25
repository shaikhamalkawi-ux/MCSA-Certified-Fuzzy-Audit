"""Six grouped ARTS records, source-column mapping documented in addendum 01."""
from stage_a import *
from zipfile import ZipFile
def arts(path,inventory):
    d=pd.read_csv(inventory)
    a={};names={}
    with ZipFile(path) as zz:
        for tension in [20,22,25,35,70,80]:
            name=f'1Hz{tension}lbtension.json'
            r=d[d.name==name];assert len(r)==1 and 'data/dataset-1/characterization datasets/' in r.source_lineage.iloc[0]
            member=[p for p in zz.namelist() if p.endswith('/'+name)];assert len(member)==1
            raw=zz.read(member[0]);assert hashlib.sha256(raw).hexdigest()==r.source_sha256.iloc[0]
            doc=json.loads(raw);data=np.array(doc['data'],float);dt=doc['dt']
            assert doc['sampling freq']==1024 and dt==1/1024 and data.shape==(10241,6) and np.isfinite(data).all() and np.allclose(np.diff(data[:,0]),dt,rtol=0,atol=1e-9)
            # time, displacement, measured friction, published velocity, actuator forces 1,2.
            a[tension]=np.column_stack([data[1:-1,1],np.diff(data[:-1,1])/dt,data[1:-1,2],data[1:-1,4:6],data[2:,2]])
            names[tension]=name
    tr=[20,25,70];ad=[22,35,80]
    z=make('ARTS_1Hz','ARTS',[a[t] for t in tr],[a[t] for t in ad],[],[names[t] for t in tr],[names[t] for t in ad],[],feature='friction force next; lag displacement, backward velocity, lag friction and both actuator forces')
    z['scores']['persistence']=float(np.sqrt(np.mean(np.concatenate([((a[t][:,-1]-a[t][:,2])/z['sd'])**2 for t in ad]))))
    return z
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--registry',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    z=arts(a.archive,a.registry);print('FROZEN',z['name'],len(z['a']),z['scores'],flush=True)
    m=flags(z);doc=json.loads(json.dumps(fold(z,m),allow_nan=False));c=Counter();replay(z,doc,m,c);doc['verification']=dict(c);doc['temporal_sampling']=compare(z,m,doc)
    a.out.mkdir(exist_ok=True,parents=True);(a.out/(z['name']+'.json')).write_text(json.dumps(doc,indent=2,allow_nan=False));print('PASS',dict(c),flush=True)
