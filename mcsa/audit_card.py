"""Reusable, fail-closed report on *verified* fixed-feature window records."""
from fractions import Fraction as F
from pathlib import Path
import csv, json, hashlib
import numpy as np
from .core import Model
from .windows import reliability_window, verify_window

VERSION = "1.1"
LEGACY_SCHEMA = "mcsa-audit-card/1.0"

def _canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("ascii")

def _digest(obj):
    return hashlib.sha256(_canonical(obj)).hexdigest()
LIMIT = "Finite represented fixed-feature model class only; not causal, metrological, or safety clearance."
def fraction(x):
    return x if isinstance(x,F) else F(str(x))
def _bounds(w):
    t=w["threshold"]
    fs=[F(t["lower_exact"]),F(t["upper_exact"])]
    losses={}
    for s in ("1","-1"):
        u=w["loss"][s]
        losses[s]={"kind":u["kind"]}
        if u["kind"]=="finite":
            losses[s].update(lower=str(F(u["lower_exact"])),upper=str(F(u["upper_exact"])))
    return {"feasibility":{"lower":str(fs[0]),"upper":str(fs[1])},"loss":losses}
def decisions(bounds,tau,xi=0):
    """Classify exact brackets. This is not a certificate verifier."""
    t,x=map(fraction,(tau,xi))
    if min(t,x)<0:raise ValueError("nonnegative tolerance/radius required")
    l,u=(F(bounds["feasibility"][k]) for k in ("lower","upper"))
    if not 0<=l<=u:raise ValueError("invalid feasibility bracket")
    loss=bounds["loss"]
    for s in ("1","-1"):
        d=loss[s]
        if d["kind"] not in ("infinite","finite","open"):raise ValueError("invalid loss")
        if d["kind"]=="finite" and not l<=F(d["lower"])<=F(d["upper"]):raise ValueError("invalid loss bracket")
    def protects(s,rad):
        z=loss[s]
        return z["kind"]=="infinite" or (z["kind"]=="finite" and t+rad<F(z["lower"]))
    def sign(rad):
        pos,neg=protects("1",rad),protects("-1",rad)
        if pos and neg:raise ValueError("inconsistent protected signs")
        return "POSITIVE" if pos else "NEGATIVE" if neg else "UNRESOLVED"
    gate="COMPATIBLE" if t>=u else "INCOMPATIBLE" if t<l else "UNRESOLVED"
    nominal=sign(F(0)) if gate=="COMPATIBLE" else "WITHHELD" if gate=="INCOMPATIBLE" else "UNRESOLVED"
    if gate=="COMPATIBLE" and nominal=="UNRESOLVED" and all(loss[s]["kind"]=="finite" and F(loss[s]["upper"])<=t for s in ("1","-1")):
        nominal="NO_UNIQUE_STRICT_SIGN"
    robust_gate="ALL_COMPATIBLE" if t>=u+x else "ALL_INCOMPATIBLE" if t<max(F(0),l-x) else "NOT_CERTIFIED"
    robust=sign(x) if robust_gate=="ALL_COMPATIBLE" else "WITHHELD" if robust_gate=="ALL_INCOMPATIBLE" else "UNRESOLVED"
    return dict(gate=gate,sign=nominal,robust_gate=robust_gate,robust_sign=robust)

def model_dict(m):
    return {k:getattr(m,k).tolist() for k in ("P","Q","beta","y","a")} | {"lam":m.lam}
def fit_reference(P,Q,y,a,lam):
    """Ridge reference; no audit outcomes enter coefficient fitting."""
    P,Q,y,a=map(lambda z:np.asarray(z,dtype=float),(P,Q,y,a))
    if P.ndim!=2 or not P.shape[0] or not P.shape[1] or not np.isfinite(lam) or lam<=0:raise ValueError("bad fitting design or lambda")
    n,p=P.shape
    if y.shape!=(n,) or not np.isfinite(P).all() or not np.isfinite(y).all():raise ValueError("bad fitting response")
    b=np.linalg.lstsq(np.vstack((P/np.sqrt(n),np.sqrt(lam)*np.eye(p))),np.r_[y/np.sqrt(n),np.zeros(p)],rcond=None)[0]
    return Model(P,Q,b,y,a,lam)

def load_csv(path,lam,*,intercept=False):
    """Columns role,response,<numeric features...>; exact roles fit/audit."""
    with open(path,encoding="utf-8-sig",newline="") as f:
        reader=csv.DictReader(f)
        names=reader.fieldnames or []
        if len(names)!=len(set(names)) or not {"role","response"}<=set(names):raise ValueError("need unique role,response,feature columns")
        feats=[v for v in names if v not in ("role","response")]
        if not feats or (intercept and "intercept" in feats):raise ValueError("missing features or reserved intercept name")
        X={"fit":[],"audit":[]};Y={"fit":[],"audit":[]}
        for row in reader:
            role=row["role"]
            if role not in X or None in row:raise ValueError("row must use exact fit/audit role and schema")
            try:
                v=[float(row[c]) for c in feats];r=float(row["response"])
            except (TypeError,ValueError):raise ValueError("non-numeric or missing CSV value") from None
            if not np.isfinite([r,*v]).all():raise ValueError("nonfinite CSV value")
            X[role].append(([1.0] if intercept else [])+v);Y[role].append(r)
    if not all(X.values()):raise ValueError("both fit and audit rows required")
    return fit_reference(X["fit"],X["audit"],Y["fit"],Y["audit"],float(lam)),(["intercept"] if intercept else [])+feats

def make_bundle(model,epsilon,eta,phi0,phi1,h,tau,xi=0,*,feature_names=None,units="supplied response units",label="fixed-feature contrast",window=None):
    """Solve (or replay supplied window), verify, then produce card + private proof."""
    e,g,t,x=map(fraction,(epsilon,eta,tau,xi)); h=float(h)
    if min(e,g,t,x)<0 or not np.isfinite(h) or h<=0:raise ValueError("nonnegative budgets and positive step required")
    p0,p1=(np.asarray(z,float) for z in (phi0,phi1))
    if p0.shape!=(model.p,) or p1.shape!=(model.p,) or not np.isfinite([p0,p1]).all():raise ValueError("invalid endpoint dimensions")
    names=list(feature_names) if feature_names is not None else [f"phi{i+1}" for i in range(model.p)]
    if len(names)!=model.p or len(set(names))!=model.p or not all(isinstance(z,str) and z for z in names):raise ValueError("distinct feature names required")
    if not isinstance(label,str) or not isinstance(units,str):raise ValueError("text metadata required")
    w=window if window is not None else reliability_window(model,e,g,p0,p1,h)
    if not verify_window(model,e,g,p0,p1,h,w):raise ValueError("window certificate rejected")
    b=_bounds(w);s=decisions(b,t,x)
    box=bool(np.all(np.min(model.P,axis=0)<=p0) and np.all(p0<=np.max(model.P,axis=0)) and np.all(np.min(model.P,axis=0)<=p1) and np.all(p1<=np.max(model.P,axis=0)))
    card=dict(schema="mcsa-audit-card/"+VERSION,model_sha256=model.fingerprint(),fit_rows=model.n,audit_rows=model.m,features=names,
              label=label,units=units,phi0=p0.tolist(),phi1=p1.tolist(),step=h,epsilon=str(e),eta=str(g),tau=str(t),xi=str(x),
              bounds=b,decisions=s,training_coordinate_box=box,limitation=LIMIT,evidence="verified Python arithmetic; replay bundle to independently check",causality="NOT_ASSESSED")
    card["ridge_lambda_exact"] = str(F.from_float(float(model.lam)))
    # Bind the mathematical query to the represented model, not to text labels or tolerance.
    card["query_sha256"] = _digest({k:card[k] for k in ("model_sha256","phi0","phi1","step","epsilon","eta","ridge_lambda_exact")})
    card["proof_sha256"] = _digest(w)
    card["report_sha256"] = _digest(card)
    return {"card":card,"model":model_dict(model),"window":w}
def verify_bundle(bundle):
    """Recompute metadata, exact certificate and every card field; false on any mismatch."""
    try:
        if set(bundle)!={"card","model","window"}:return False
        c=bundle["card"];m=Model(**bundle["model"])
        got=make_bundle(m,c["epsilon"],c["eta"],c["phi0"],c["phi1"],c["step"],c["tau"],c["xi"],feature_names=c["features"],units=c["units"],label=c["label"],window=bundle["window"])
        if c.get("schema")==LEGACY_SCHEMA:
            # A C19 card has no content digests; all original fields still replay.
            for k in ("ridge_lambda_exact","query_sha256","proof_sha256","report_sha256"):
                del got["card"][k]
            got["card"]["schema"]=LEGACY_SCHEMA
        # Canonical serialization distinguishes booleans/integers and rejects nonfinite numbers.
        return _canonical(got["card"])==_canonical(c)
    except (KeyError,TypeError,ValueError,ArithmeticError,OverflowError,AttributeError):return False
def reissue_bundle(bundle,tau,xi=0):
    """Verify the input proof and reissue a report at new tolerance/radius, without solving."""
    if not verify_bundle(bundle):
        raise ValueError("input bundle rejected")
    c=bundle["card"]
    return make_bundle(Model(**bundle["model"]),c["epsilon"],c["eta"],c["phi0"],c["phi1"],c["step"],tau,xi,
                       feature_names=c["features"],units=c["units"],label=c["label"],window=bundle["window"])

def main(argv=None):
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="cmd",required=True)
    a=sub.add_parser("audit");a.add_argument("csv");a.add_argument("output");a.add_argument("--lambda",dest="lam",type=float,required=True)
    for k in ("epsilon","eta","tau"):a.add_argument("--"+k,required=True)
    a.add_argument("--xi",default="0");a.add_argument("--phi0",required=True);a.add_argument("--phi1",required=True);a.add_argument("--step",type=float,required=True)
    a.add_argument("--intercept",action="store_true");a.add_argument("--units",default="supplied response units");a.add_argument("--label",default="fixed-feature contrast")
    v=sub.add_parser("verify");v.add_argument("bundle")
    r=sub.add_parser("reissue");r.add_argument("bundle");r.add_argument("output");r.add_argument("--tau",required=True);r.add_argument("--xi",default="0")
    args=p.parse_args(argv)
    if args.cmd=="audit":
        m,n=load_csv(args.csv,args.lam,intercept=args.intercept)
        b=make_bundle(m,args.epsilon,args.eta,json.loads(args.phi0),json.loads(args.phi1),args.step,args.tau,args.xi,feature_names=n,units=args.units,label=args.label)
        Path(args.output).write_text(json.dumps(b,indent=2,allow_nan=False)+"\n")
        print(json.dumps(b["card"],indent=2))
    elif args.cmd=="reissue":
        if Path(args.bundle).resolve()==Path(args.output).resolve():
            p.error("reissue output must differ from input")
        b=reissue_bundle(json.loads(Path(args.bundle).read_text()),args.tau,args.xi)
        Path(args.output).write_text(json.dumps(b,indent=2,allow_nan=False)+"\n")
        print(json.dumps(b["card"],indent=2))
    else:
        ok=verify_bundle(json.loads(Path(args.bundle).read_text()))
        print("VERIFIED" if ok else "REJECTED");return 0 if ok else 1
    return 0
if __name__=="__main__":raise SystemExit(main())
