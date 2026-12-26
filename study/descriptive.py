"""Post hoc comparisons at the 90 center requests. Keep the learned map fixed."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys,json
from run import basis

def summaries(root):
    rows=[]
    for file in sorted((root/'audits').glob('*.json')):
        d=json.loads(file.read_text());r=d['report']
        z=np.load(file.with_suffix('.npz'));ix=z['train_ids']
        dom=r['domain']
        df=pd.read_csv(root/(dom+'.csv')).iloc[ix]
        x=(df[r['features']].to_numpy()-r['input_mean'])/r['input_sd']
        phi=basis(r['family'],x)
        P=z['P'];b=z['b'];y=z['y']
        assert np.array_equal(P,phi(x))
        keys=df.record
        if dom=='hydraulic':keys=keys//21
        if dom=='solar':keys=pd.to_datetime(keys).dt.to_period('W-SUN')
        codes,clusters=pd.factorize(keys)
        g=len(clusters)
        rng=np.random.default_rng(1729+100*['battery','hydraulic','solar'].index(dom)+r['fold'])
        W=rng.multinomial(g,np.ones(g)/g,1000)[:,codes]
        W=W/W.sum(1,keepdims=True)
        gram=(W@(P[:,:,None]*P[:,None,:]).reshape(len(P),-1)).reshape(-1,len(b),len(b))
        coefs=np.linalg.solve(gram+.001*np.eye(len(b)),(W@(P*y[:,None]))[:,:,None])[:,:,0]
        for fx in r['effects'][2:]:
            j=r['features'].index(fx['feature'])
            v=np.array(r['anchor']);u=v.copy();u[j]+=.25
            c=(phi(u)[0]-phi(v)[0])/.25
            nom=c@b;assert abs(nom-fx['nominal'])<1e-10
            boot=coefs@c
            agree=int((np.sign(nom)==np.sign(boot)).sum())
            def average(angles,lo,hi):
                L=angles.copy();R=angles.copy()
                L[:,j]=lo;R[:,j]=hi
                return float(((phi(R)-phi(L))@b).mean()/(hi-lo))
            pdp=average(x,v[j],u[j])
            cuts=np.unique(np.quantile(x[:,j],np.linspace(0,1,11)))
            bins=np.searchsorted(cuts[1:-1],x[:,j],side='left')
            i=np.searchsorted(cuts[1:-1],v[j],side='left')
            ale=average(x[bins==i],cuts[i],cuts[i+1])
            rows.append(dict(case=file.stem,feature=fx['feature'],domain=dom,clusters=g,nominal=nom,
                    same_of_1000=agree,pdp=pdp,ale_bin_slope=ale,ale_rows=int((bins==i).sum()),
                    first_pass=fx['status'],pdp_agrees=bool(pdp*nom>0),ale_agrees=bool(ale*nom>0)))
    t=pd.DataFrame(rows);assert len(t)==90
    t.to_csv(root/'descriptive.csv',index=False)
    print(t.groupby('domain').clusters.agg(['min','max']))
    print(t.groupby('first_pass').agg(n=('nominal','size'),pdp=('pdp_agrees','sum'),ale=('ale_agrees','sum')))
    for cut in (900,950,990,1000):
        a=t[t.same_of_1000>=cut]
        print(cut,len(a),a.first_pass.value_counts().to_dict())
    print(t[~(t.ale_agrees&t.pdp_agrees)].to_string(index=False))
if __name__=='__main__':summaries(Path(sys.argv[1]))
