"""Execute fixed benchmark; fail on any unsound strict/gate assertion."""
import argparse,csv,json,collections
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from mcsa import Model,reliability_window
from mcsa.audit_card import make_bundle, decisions
from cases import cases,TAUS,RADII
from exact_oracle import oracle,expected,truth_in_k,truth_residual
def run(dest):
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    summary=collections.Counter();groups=collections.defaultdict(collections.Counter)
    casesout=[];public=[];rows=[];wmax=F(0)
    with (dest/"bundles.jsonl").open("w") as proof:
        for c in cases():
            f,los=oracle(c);theta=np.array(c["theta4"])/4;b=np.array(c["beta4"])/4
            m=Model(np.eye(2),c["Q"],b,2*b,np.array(c["a4"])/4,.5)
            pp={"id":c["id"],"geometry":c["geometry"],"error":c["error"],"reference":b.tolist(),"latent":theta.tolist(),"queries":[]}
            summary["models"]+=1;tin=truth_in_k(c);tr=truth_residual(c)
            for j in (0,1):
                p=np.eye(2)[j];w=reliability_window(m,1,2,np.zeros(2),p,1)
                bun=make_bundle(m,1,2,np.zeros(2),p,1,TAUS[2],RADII[1],feature_names=["x1","x2"],units="synthetic response units",label=f"x{j+1}",window=w)
                proof.write(json.dumps({"id":c["id"],"j":j,"bundle":bun},allow_nan=False)+"\n")
                bounds=bun["card"]["bounds"];br=bounds["feasibility"];l,u=F(br["lower"]),F(br["upper"]);assert l<=f<=u
                wmax=max(wmax,u-l);summary["query_certificates"]+=1;summary["endpoint_enclosures"]+=1
                ls=los[j]
                for s,o in zip(("1","-1"),ls):
                    z=bounds["loss"][s];summary["endpoint_enclosures"]+=1
                    if z["kind"]=="infinite":assert o is None
                    elif z["kind"]=="finite":
                        assert o is not None and F(z["lower"])<=o<=F(z["upper"])
                        wmax=max(wmax,F(z["upper"])-F(z["lower"]))
                    else:summary["open_loss"]+=1
                pp["queries"].append({"j":j,"bounds":bounds,"oracle_f":str(f),"oracle_loss":[None if z is None else str(z) for z in ls]})
                casesout.append({"case":c["id"],"j":j,"f":str(f),"loss_plus":str(ls[0]),"loss_minus":str(ls[1]),"bounds":bounds,"truth_in_K":tin,"truth_residual":str(tr)})
                for t in TAUS:
                    for x in RADII:
                        d=decisions(bounds,t,x);o=expected(f,ls,t,x);summary["radius_evaluations"]+=1
                        nom_in=tin and tr<=t;rob_in=tin and tr+x<=t
                        truth="POSITIVE" if theta[j]>0 else "NEGATIVE" if theta[j]<0 else "ZERO"
                        for k,abst in [("gate","UNRESOLVED"),("sign","UNRESOLVED"),("robust_gate","NOT_CERTIFIED"),("robust_sign","UNRESOLVED")]:
                            if d[k]!=abst:assert d[k]==o[k],(c,j,t,x,k,d,o)
                        assert d["robust_sign"] not in ("POSITIVE","NEGATIVE") or d["sign"]==d["robust_sign"]
                        ct=groups[c["geometry"]+"|"+c["error"]]
                        # Nominal once per tolerance, independent of xi.
                        if x==0:
                            summary["nominal_evaluations"]+=1
                            summary["nominal_"+d["gate"]]+=1;summary["nominal_sign_"+d["sign"]]+=1
                            summary["nominal_oracle_"+o["sign"]]+=1
                            ct["nominal"]+=1
                            if d["sign"] in ("POSITIVE","NEGATIVE"):
                                ct["nominal_protected"]+=1
                                summary["nominal_protected_included" if nom_in else "nominal_protected_excluded"]+=1
                                if d["sign"]!=truth:
                                    assert not nom_in
                                    summary["nominal_latent_disagree_excluded"]+=1
                            if o["sign"] in ("POSITIVE","NEGATIVE") and d["sign"]=="UNRESOLVED":summary["nominal_missed_oracle_sign"]+=1
                            base="POSITIVE" if b[j]>0 else "NEGATIVE" if b[j]<0 else "ZERO"
                            if base!="ZERO":
                                summary["reference_calls"]+=1
                                if base!=truth:summary["reference_latent_disagree"]+=1
                                if nom_in:
                                    summary["reference_calls_included"]+=1
                                    if base!=truth:summary["reference_latent_disagree_included"]+=1
                        summary["robust_"+d["robust_gate"]]+=1;summary["robust_sign_"+d["robust_sign"]]+=1
                        summary["robust_oracle_"+o["robust_sign"]]+=1
                        ct["radius"]+=1
                        if d["robust_sign"] in ("POSITIVE","NEGATIVE"):
                            ct["robust_protected"]+=1
                            summary["robust_protected_included" if rob_in else "robust_protected_excluded"]+=1
                            if d["robust_sign"]!=truth:
                                assert not rob_in
                                summary["robust_latent_disagree_excluded"]+=1
                        if o["robust_sign"] in ("POSITIVE","NEGATIVE") and d["robust_sign"]=="UNRESOLVED":summary["robust_missed_oracle_sign"]+=1
                        rows.append(dict(case=c["id"],geometry=c["geometry"],error=c["error"],query=j+1,tau=str(t),xi=str(x),truth=truth,truth_in_nominal=nom_in,truth_in_robust=rob_in,**d,**{"oracle_"+k:v for k,v in o.items()}))
            public.append(pp)
            if summary["models"]%20==0:print(f"Completed {summary['models']} cases",flush=True)
    summary["false_conclusive_assertions"]=0
    for k in ("nominal_missed_oracle_sign","robust_missed_oracle_sign","nominal_latent_disagree_excluded","robust_latent_disagree_excluded","open_loss"):summary.setdefault(k,0)
    out={"schema":"mcsa-bench-v1","tau":[str(t) for t in TAUS],"xi":[str(x) for x in RADII],"summary":dict(summary),"groups":dict(groups),"max_finite_bracket_width":str(wmax)}
    (dest/"summary.json").write_text(json.dumps(out,indent=2)+"\n")
    (dest/"cases.json").write_text(json.dumps(casesout,indent=2)+"\n")
    (dest/"public.json").write_text(json.dumps(out|{"cases":public},separators=(",",":"))+"\n")
    with (dest/"evaluations.csv").open("w",newline="") as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    print(json.dumps(out,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("out");args=p.parse_args();run(args.out)
