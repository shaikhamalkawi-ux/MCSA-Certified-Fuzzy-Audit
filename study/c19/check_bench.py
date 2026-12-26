"""Independent 2D rational polygon clipping replay, plus certificate verification.
Does not import the primary vertex enumerator or benchmark runner.
"""
import argparse,csv,json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from mcsa.audit_card import verify_bundle
from cases import cases,TAUS,RADII
def clip(poly,r,h):
    if not poly:return []
    def g(p):return sum(x*y for x,y in zip(r,p))-h
    out=[]
    for a,b in zip(poly,poly[1:]+poly[:1]):
        p,q=g(a),g(b)
        if p<=0:out.append(a)
        if (p<0<q) or (q<0<p):
            out.append(tuple(x+(y-x)*p/(p-q) for x,y in zip(a,b)))
        # boundary points retained by their own next edge.
    return list(dict.fromkeys(out))
def polygon(c,tau):
    if tau<0:return []
    b=[F(x,4) for x in c["beta4"]];a=[F(x,4) for x in c["a4"]]
    x,y=b;v=[(x-1,y-1),(x+1,y-1),(x+1,y+1),(x-1,y+1)]
    for r,z in zip(c["Q"],a):
        d=sum(x*y for x,y in zip(r,b));mr=tuple(-x for x in r)
        for rr,h in [(r,d+1),(mr,1-d),(r,z+tau),(mr,tau-z)]:
            v=clip(v,rr,h)
            if not v:return []
    return v
def sign(p,j):
    if not p:return "WITHHELD"
    if min(v[j] for v in p)>0:return "POSITIVE"
    if max(v[j] for v in p)<0:return "NEGATIVE"
    return "NO_UNIQUE_STRICT_SIGN"
def run(path):
    path=Path(path);cc={c["id"]:c for c in cases()}
    records={}
    for line in (path/"bundles.jsonl").open():
        b=json.loads(line)
        assert verify_bundle(b["bundle"]),b["id"]
        key=(b["id"],b["j"]);assert key not in records
        records[key]=b["bundle"]
    assert len(records)==240
    @lru_cache(None)
    def region(k,t):return polygon(cc[k],t)
    counts={"windows_verified":len(records),"nominal":0,"radius":0,"false_assertions":0,"threshold_checks":0}
    for row in json.loads((path/"cases.json").read_text()):
        k,j=row["case"],row["j"];f=F(row["f"]);p=region(k,f)
        assert p and not region(k,f-F(1,4096))
        counts["threshold_checks"]+=1
        for s,key in ((1,"loss_plus"),(-1,"loss_minus")):
            rr=(s,0) if j==0 else (0,s)
            if row[key]=="None":
                # At a sufficiently large tolerance (all bounded candidates admitted).
                assert not clip(region(k,F(100)),rr,F(0))
            else:
                z=F(row[key]);assert clip(region(k,z),rr,F(0))
                assert not clip(region(k,z-F(1,4096)),rr,F(0))
            counts["threshold_checks"]+=1
    seen=set()
    c_nom=c_rob=0
    with (path/"evaluations.csv").open() as fp:
        for row in csv.DictReader(fp):
            k=row["case"];j=int(row["query"])-1;t=F(row["tau"]);x=F(row["xi"])
            key=(k,j,t,x);assert key not in seen;seen.add(key)
            assert (k,j) in records and t in TAUS and x in RADII
            if x==0:counts["nominal"]+=1
            p=region(k,t);inside=region(k,t-x);outside=region(k,t+x)
            o={"gate":"COMPATIBLE" if p else "INCOMPATIBLE","sign":sign(p,j),"robust_gate":"ALL_COMPATIBLE" if inside else "ALL_INCOMPATIBLE" if not outside else "NOT_CERTIFIED","robust_sign":sign(outside,j) if inside else "WITHHELD" if not outside else "UNRESOLVED"}
            if o["robust_sign"]=="NO_UNIQUE_STRICT_SIGN":o["robust_sign"]="UNRESOLVED"
            for a,b in o.items():
                assert row["oracle_"+a]==b,(key,a,row["oracle_"+a],b)
                if row[a] not in ("NOT_CERTIFIED","UNRESOLVED"):assert row[a]==b,(key,a,row[a],b)
            if x==0:
                c_nom+=row["sign"] in ("POSITIVE","NEGATIVE")
            c_rob+=row["robust_sign"] in ("POSITIVE","NEGATIVE")
            counts["radius"]+=1
    assert counts["nominal"]==1440 and counts["radius"]==4320
    s=json.loads((path/"summary.json").read_text())["summary"]
    assert c_nom==s.get("nominal_sign_POSITIVE",0)+s.get("nominal_sign_NEGATIVE",0)
    assert c_rob==s.get("robust_sign_POSITIVE",0)+s.get("robust_sign_NEGATIVE",0)
    counts.update(nominal_protected=c_nom,robust_protected=c_rob)
    (path/"independent_replay.json").write_text(json.dumps(counts,indent=2)+"\n")
    print(json.dumps(counts,indent=2))
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("path");run(a.parse_args().path)
