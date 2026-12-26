"""Apply the report adapter to one preselected supported operating query per frozen fit.
No refit; 90% C18 two-endpoint radius is a candidate tolerance, not hard measurement error.
Private input arrays remain in the C18 archives. Publish only grouped counts.
"""
import argparse,csv,json
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
import numpy as np
from mcsa import Model
from mcsa.audit_card import make_bundle,verify_bundle
def run(root,out):
    root,out=Path(root),Path(out)
    fits={(r["domain"],int(r["fold"]),r["family"]):r for r in csv.DictReader((root/"results_C18/fits.csv").open()) if r["level"]=="90"}
    prev={(r["domain"],int(r["fold"]),r["family"],int(r["index"])):r for r in csv.DictReader((root/"results_C18/queries.csv").open()) if r["level"]=="90"}
    counts=defaultdict(Counter);allcards=[];skipped=[];inspected=0
    for src in ("results","results_C15"):
        d=root/src
        for path in sorted((d/"audits").glob("*.json")):
            r=json.loads(path.read_text());report=r["report"];key=(report["domain"],report["fold"],report["family"])
            ws=json.loads((d/"windows"/path.name).read_text())
            inspected+=1
            first=next(((i,w) for i,w in enumerate(ws) if w["supported"] and w.get("anchor_type",w.get("kind"))!="reference"),None)
            if first is None:
                skipped.append(path.name);counts[key[0]]["no_supported_operating_query"]+=1
                continue
            i,w=first
            t=next(c["certificate"] for c in r["certificates"] if c["scope"]=="full" and c["kind"]=="threshold")
            win=w.get("window") or {"threshold":t,"input":w["input"],"loss":w["loss"]}
            tau=F(fits[key]["endpoint_radius_exact"]);xi=F(1,100)
            with np.load(path.with_suffix(".npz"),allow_pickle=False) as z:
                m=Model(z["P"],z["Q"],z["b"],z["y"],z["a"],.001)
            bundle=make_bundle(m,t["epsilon"],t["eta"],w["phi0"],w["phi1"],w["h"],tau,xi,units="training-standardized response; step in standardized input",label=w["feature"],window=win)
            c=bundle["card"];s=c["decisions"];before=prev[key+(i,)]["mcsa"];after={"POSITIVE":"protected_+","NEGATIVE":"protected_-","NO_UNIQUE_STRICT_SIGN":"no_strict_sign","WITHHELD":"incompatible","UNRESOLVED":"unresolved_gate" if s["gate"]=="UNRESOLVED" else "unresolved_sign"}[s["sign"]]
            assert before==after,(key,i,before,after)
            counts[key[0]]["cards"]+=1;counts[key[0]]["gate_"+s["gate"]]+=1;counts[key[0]]["sign_"+s["sign"]]+=1;counts[key[0]]["robust_"+s["robust_sign"]]+=1
            allcards.append({"archive":src,"fit":path.name,"query_index":i,"card":c,"C18_decision":before})
            if len(allcards)%15==0:print(f"{len(allcards)} reports replayed",flush=True)
    assert inspected==105 and len(allcards)+len(skipped)==105
    out.mkdir(exist_ok=True,parents=True)
    (out/"engineering_cards_PRIVATE.json").write_text(json.dumps(allcards,indent=2)+"\n")
    s={"fits_inspected":inspected,"skipped_fits":skipped,"cards":len(allcards),"identical_c18_decisions":len(allcards),"selection":"first supported operating query in stored order per fit","tau":"C18 nominal 90% two-endpoint radius; candidate tolerance only","xi":"1/100 response SD; hypothetical independent row perturbation","domains":dict(counts)}
    (out/"engineering_aggregate.json").write_text(json.dumps(s,indent=2)+"\n")
    print(json.dumps(s,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("archive");p.add_argument("out");a=p.parse_args();run(a.archive,a.out)
