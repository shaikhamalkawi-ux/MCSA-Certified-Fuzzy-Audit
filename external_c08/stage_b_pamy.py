"""PAMY2 frozen grouped pilot. Uses native segments and verified source registries."""
from stage_a import *
if hasattr(sys,"set_int_max_str_digits"): sys.set_int_max_str_digits(0)
from zipfile import ZipFile
from io import BytesIO

def setup(root,parent_registry,segment_registry,all_parents=False):
    pr=pd.read_csv(parent_registry);sr=pd.read_csv(segment_registry)
    ids=sorted(pr.loc[pr.fast_segments+pr.slow_segments>0,'parent_id'])
    assert len(ids)==38 and len(sr)==2250 and sr.rows.sum()==19648514
    selected=ids if all_parents else [ids[i] for i in np.linspace(0,len(ids)-1,12,dtype=int)]
    result={'Fast':{},'Slow':{}};counts=[]
    for k in selected:
        parent=pr[pr.parent_id==k].iloc[0];seg=sr[sr.parent_id==k].sort_values('source_row_first')
        assert (seg.source_row_first.to_numpy()[1:]>seg.source_row_last.to_numpy()[:-1]).all()
        assert len(seg)==parent.fast_segments+parent.slow_segments
        role='audit' if ids.index(k)%3==2 else 'train'
        p=root/f'pamy_data_{k}__part_001.zip'
        with ZipFile(p) as zz:
            assert zz.testzip() is None
            meta=[v for v in zz.namelist() if v.endswith('/metadata.json')]
            assert len(meta)==1
            meta=json.loads(zz.read(meta[0]));assert meta['parent_id']==k and meta['source_sha256']==parent['sha256']
            keys={v['name']:v['array_key'] for v in meta['columns']}
            batches={Path(v).name:v for v in zz.namelist() if v.endswith('.npz')}
            assert set(batches)==set(seg.segment_name)
            for _,row in seg.iterrows():
                raw=zz.read(batches[row.segment_name]);assert hashlib.sha256(raw).hexdigest()==row.sha256 and len(raw)==row.bytes
                with np.load(BytesIO(raw),allow_pickle=False) as q:
                    idx=q['source_row_0based'];assert len(idx)==row.rows and idx[0]==row.source_row_first and idx[-1]==row.source_row_last
                    vals=np.column_stack([q[keys[v]] for v in ['time_stamp','position_0','velocity_0','desired_pressure_0_ago','desired_pressure_0_antago']])
                    assert np.isfinite(vals).all() and (np.diff(vals[:,0])>0).all()
                    cuts=np.flatnonzero(np.diff(idx)!=1)+1
                    for j,part in enumerate(np.split(vals,cuts)):
                        if len(part)<129:
                            counts.append([k,row.label,role,row.segment_name,j,len(part),0,'short_contiguous_run'])
                            continue
                        a=np.column_stack([part[:-1,1:],np.diff(part[:,1])])
                        result[row.label].setdefault(k,[]).append((row.segment_name+f'_run{j}',a))
                        counts.append([k,row.label,role,row.segment_name,j,len(part),len(a),'eligible'])
        print('SOURCE PASS',k,role,len(seg),flush=True)
    return result,ids,counts

def work(label,result,ids,out,all_parents):
    tr=[];tn=[];ad=[];an=[]
    for k,rec in result[label].items():
        if ids.index(k)%3==2:
            ad.extend(a for _,a in rec);an.extend(s for s,_ in rec)
        else:
            tr.append(np.vstack([a for _,a in rec]));tn.append(str(k))
    name='PAMY2_'+label+('_full' if all_parents else '_pilot')
    z=make(name,'PAMY2',tr,ad,[],tn,an,[],feature='joint0 position increment; current position, velocity, desired agonist and antagonist pressure')
    z['scores']['persistence']=float(np.sqrt(np.mean(np.concatenate([(a[:,-1]/z['sd'])**2 for a in ad]))))
    print('FROZEN',name,len(z['a']),len(ad),z['scores'],z['tau'],z['td'],flush=True)
    m=flags(z); doc=json.loads(json.dumps(fold(z,m),allow_nan=False));c=Counter();replay(z,doc,m,c);doc['verification']=dict(c);doc['temporal_sampling']=compare(z,m,doc)
    (out/(name+'.json')).write_text(json.dumps(doc,indent=2,allow_nan=False));print('PASS',name,dict(c),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--parents',type=Path,required=True);p.add_argument('--segments',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--full',action='store_true');a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    result,ids,counts=setup(a.root,a.parents,a.segments,a.full)
    pd.DataFrame(counts,columns=['parent','rate','split','record','run','source_rows','eligible_rows','status']).to_csv(a.out/'PAMY2_eligibility.csv',index=False)
    for label in ['Fast','Slow']:work(label,result,ids,a.out,a.full)
