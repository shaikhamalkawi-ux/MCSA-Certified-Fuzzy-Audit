"""Rebuild all descriptive tables from archived cases, without an optimizer."""
from pathlib import Path
import numpy as np
import json, sys
import pandas as pd
from fractions import Fraction as F
from collections import Counter
from mcsa.core import _out
def get(f):return json.loads(f.read_text())
def make(root):
    qs=[];fits=[]
    for f in sorted((root/'audits').glob('*.json')):
        d=get(f);r=d['report'];z=np.load(f.with_suffix('.npz'))
        m={k:r[k] for k in ('domain','fold','family')}
        db=pd.read_csv(root/(r['domain']+'.csv'));xx=(db[r['features']].values[z['train_ids']]-r['input_mean'])/r['input_sd']
        med=int(np.argmin(np.sum((xx-np.median(xx,axis=0))**2,1)))
        mean=int(np.argmin(np.sum(xx**2,1)))
        tr=get(root/'compare'/f.name)['comparisons'];ip=get(root/'inputs'/f.name)['comparisons']
        res=z['a'];a=np.sqrt(np.mean(res*res))
        naive=None
        if r['domain']=='battery':
            x=db.iloc[z['audit_ids']];naive=float(np.sqrt(np.mean((x.previous_capacity_Ah-x.target)**2)))
        fits.append(dict(**m,mean_id=z['train_ids'][mean],median_id=z['train_ids'][med],train_sd=r['output_sd'],
              rmse=r['rmse'],mae=r['mae'],nrmse=r['nrmse'],mean_rmse=a*r['output_sd'],persistence_rmse=naive,
              n=r['audit_rows'],grid_n=r['grid_rows'],q95=r['tau'][0],maximum=r['tau'][1],
              **{scope+str(j):s=='NONEMPTY' for scope,v in r['states'].items() for j,s in enumerate(v['gates'])}))
        for j,i in enumerate(ip):
            full=r['effects'][2+j]
            assert full['scope']=='full' and full['feature']==i['feature']==tr[j]['feature']
            qs.append(dict(**m,feature=i['feature'],training=tr[j]['training_only'],input=i['input_only'],
                           grid=r['effects'][j]['status'],full=full['status'],supported=full['supported']))
    t=pd.DataFrame(fits);q=pd.DataFrame(qs)
    t.to_csv(root/'fits.csv',index=False);q.to_csv(root/'ablation.csv',index=False)
    for name,u in list(t.groupby('domain'))+[('all',t),('fold4',t[t.fold==4])]:
        v=u[u.family!='affine'];k=u[u.family=='affine'].set_index(['domain','fold']).rmse
        print(name,'N',u.n.sum(),'median_diff',(u.mean_id!=u.median_id).sum()/5,'gates',u[['grid0','full0','grid1','full1']].sum().values,
              'better mean,persistence,affine',sum(u.rmse<u.mean_rmse),sum(u.rmse<u.persistence_rmse),sum(v.rmse.values<k.loc[list(zip(v.domain,v.fold))].values))
    print(q.groupby('domain').full.value_counts().unstack().fillna(0))
    for x in ['training','input','grid']:
        print(pd.crosstab(q[x],q.full))
    print(pd.crosstab(q.training,q.input))
    print(t.groupby(['domain','fold'])[['q95','maximum','mean_rmse','rmse','persistence_rmse','nrmse']].median().round(4).to_string())
    print('grid losses by fold',t.groupby('fold')[['grid0','full0','grid1','full1']].sum())
    print('support:',q.supported.value_counts())
def windows(root,out):
    public=[];rows=[]
    for f in sorted((root/'windows').glob('*.json')):
        d=get(root/'audits'/f.name);r=d['report']
        t=next(k['certificate'] for k in d['certificates'] if k['kind']=='threshold' and k['scope']=='full')
        lf,uf=map(F,[t['lower_exact'],t['upper_exact']])
        for item in get(f):
            a=item['anchor_type'];a='center' if a=='reference' else a
            p=dict(domain=r['domain'],fold=r['fold'],family=r['family'],feature=item['feature'],anchor=a,h=item['h'],
                   supported=item['supported'],uf=_out(uf,True),lp=None,ln=None)
            rec=dict(anchor_id=item['anchor_id'],lf=_out(lf,False),tau=r['tau'][1],output_sd=r['output_sd'],status='unsupported',sign=0)
            if item['supported']:
                rec.update(status='no_interval',input=item['input']['status'])
                for key,side in [('1','lp'),('-1','ln')]:
                    b=item['loss'][key]
                    if b['kind']=='open':
                        rec.update(status='open')
                    elif b['kind']=='infinite':
                        p[side]='inf';rec.update(status='inherited',sign=int(key))
                    else:
                        l,u=F(b['lower_exact']),F(b['upper_exact'])
                        p[side]=_out(l,False)
                        rec['upper_'+side]=_out(u,True)
                        rec['gap_'+side]=_out(u-l,True)
                        if l>uf:
                            rec.update(status='finite',sign=int(key),width_lb=_out(l-uf,False),width_ub=_out(u-lf,True),
                                 native_width_lb=_out((l-uf)*F(r['output_sd']),False),
                                 relative_lb=_out((l-uf)/uf,False) if lf>0 else None,
                                 relative_ub=_out((u-lf)/lf,True) if lf>0 else None,
                                 contains_wide=uf<=F(str(r['tau'][1]))<l)
            public.append(p);rows.append({**p,**rec})
    allrows=pd.DataFrame(rows)
    allrows.to_csv(root/'windows_table.csv',index=False)
    if len(public)==1305:out.write_text(json.dumps(public,separators=(',',':'),allow_nan=False))
    for kind,part in [('center',allrows[allrows.anchor=='center']),('operating',allrows[allrows.anchor!='center'])]:
        print(kind,len(part))
        for field in ['domain','family','h','anchor']:
            print(pd.crosstab(part[field],part.status).to_string())
        f=part[part.status=='finite']
        if len(f):
            print(f.groupby('domain')[['width_lb','relative_lb']].agg(['min','median','max']))
            print('survive',[(v,int((f.width_lb>2*v).sum())) for v in [0,.001,.005,.01,.025]],'wide',f.contains_wide.sum())
        print('consensus',part.groupby(['domain','fold','feature','anchor','h']).sign.apply(lambda x:abs(x.sum())==5).sum())
    if len(public)==1305:
        groups=[]
        for key,part in allrows.groupby(['domain','fold','feature','anchor','h']):
            assert len(part)==5
            if not part.supported.all():continue
            s=int(part.sign.sum()/5)
            mx=part.uf.max();lo=0
            if s:
                lo=min(float(v) for v in part['lp' if s>0 else 'ln'])
            groups.append(dict(zip(['domain','fold','feature','anchor','h'],key),sign=s,shared=lo>mx,start=mx,end=lo if s else None))
        c=pd.DataFrame(groups);c.to_csv(root/'shared.csv',index=False)
        print('shared',c.groupby([c.anchor=='center','domain']).shared.agg(['sum','size']).to_string())
if __name__=='__main__':
    root=Path(sys.argv[1]);make(root)
    if len(sys.argv)>2:windows(root,Path(sys.argv[2]))
