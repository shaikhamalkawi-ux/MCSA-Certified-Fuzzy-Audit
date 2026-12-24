/* MCSA browser companion. Original code, CC0-1.0.
   Exact rational calculations on the represented binary64 model. */
export class R {
  constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("Zero denominator");if(d<0n){n=-n;d=-d}let a=n<0n?-n:n,b=d;while(b){[a,b]=[b,a%b]}this.n=n/a;this.d=d/a}
  add(x){return new R(this.n*x.d+x.n*this.d,this.d*x.d)}
  sub(x){return this.add(x.neg())}
  mul(x){return new R(this.n*x.n,this.d*x.d)}
  div(x){return new R(this.n*x.d,this.d*x.n)}
  neg(){return new R(-this.n,this.d)}
  abs(){return this.n<0n?this.neg():this}
  cmp(x){let z=this.n*x.d-x.n*this.d;return z>0n?1:z<0n?-1:0}
  sq(){return this.mul(this)}
  num(){return Number(this.n)/Number(this.d)}
  str(){return this.d===1n?String(this.n):this.n+"/"+this.d}
}
export const zero=new R(0),one=new R(1),two=new R(2),four=new R(4)
const min=(a,b)=>a.cmp(b)<=0?a:b,max=(a,b)=>a.cmp(b)>=0?a:b,sum=a=>a.reduce((s,v)=>s.add(v),zero)
const dot=(a,b)=>sum(a.map((x,i)=>x.mul(b[i]))),absmax=a=>a.reduce((s,v)=>max(s,v.abs()),zero)
export function decimal(x){
  if(typeof x==="string" && x.includes("/")){let [a,b,...extra]=x.split("/");if(extra.length||!/^[-+]?\d+$/.test(a)||!/^[-+]?\d+$/.test(b))throw Error("Invalid fraction");return new R(a,b)}
  let s=String(x).trim(),m=/^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/.exec(s);if(!m||!(m[2]||m[3]))throw Error("Invalid decimal");
  let digs=(m[2]||"")+(m[3]||""),k=(m[3]||"").length-Number(m[4]||0);if(Math.abs(k)>500||digs.length>500)throw Error("Decimal too large");
  let n=BigInt(digs)*(m[1]==="-"?-1n:1n);return k>=0?new R(n,10n**BigInt(k)):new R(n*10n**BigInt(-k));
}
export function binary(x){
  x=Number(x);if(!Number.isFinite(x))throw Error("Model values must be finite");
  let a=new ArrayBuffer(8),v=new DataView(a);v.setFloat64(0,x,false);let u=v.getBigUint64(0,false),sign=(u>>63n)?-1n:1n,e=Number((u>>52n)&2047n),m=u&((1n<<52n)-1n);
  let k=e?e-1023-52:-1074;if(e)m|=1n<<52n;return k>=0?new R(sign*m*(1n<<BigInt(k))):new R(sign*m,1n<<BigInt(-k))
}
const ceil=x=>x.n>=0n?(x.n+x.d-1n)/x.d:x.n/x.d;
function isqrt(x){if(x<0n)throw Error("Negative square root");if(x<2n)return x;let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){let z=(y+x/y)>>1n;if(z>=y)return y;y=z}}
function validated(model){
  const {P,Q,beta,y,a,lam}=model;
  if(!Array.isArray(P)||!Array.isArray(Q)||!Array.isArray(beta)||!Array.isArray(y)||!Array.isArray(a)||!P.length||!Q.length||!beta.length||P.length!==y.length||Q.length!==a.length||!P.every(v=>Array.isArray(v)&&v.length===beta.length)||!Q.every(v=>Array.isArray(v)&&v.length===beta.length))throw Error("Inconsistent model dimensions");
  if(P.length+Q.length>3000||beta.length>100)throw Error("Browser limit: 3,000 total rows and 100 coefficients; use Python for larger inputs.");
  let x=[...P.flat(),...Q.flat(),...beta,...y,...a,lam];if(x.some(v=>typeof v!=="number"||!Number.isFinite(v))||lam<=0)throw Error("Use finite numeric arrays and positive lambda.");
  return {P,Q,beta,y,a,lam}
}
function exact(model,ep,et){
  const m=validated(model),eps=decimal(ep),eta=decimal(et);if(eps.cmp(zero)<0||eta.cmp(zero)<0)throw Error("Budgets must be nonnegative");
  const P=m.P.map(r=>r.map(binary)),Q=m.Q.map(r=>r.map(binary)),b=m.beta.map(binary),y=m.y.map(binary),a=m.a.map(binary),lam=binary(m.lam),n=new R(P.length);
  const rr=P.map((r,i)=>dot(r,b).sub(y[i])),r=Q.map((v,i)=>dot(v,b).sub(a[i]));
  const J=sum(rr.map(x=>x.sq())).div(n).add(lam.mul(dot(b,b))),cap=one.add(eta).mul(J),B=new R(isqrt(ceil(cap.div(lam)))+1n).add(absmax(b));
  function vals(d){let pp=P.map(r=>dot(r,d)),qq=Q.map(r=>dot(r,d)),w=b.map((x,i)=>x.add(d[i]));let res=rr.map((x,i)=>x.add(pp[i]));
    return {p:absmax(pp),q:absmax(qq),cost:sum(res.map(x=>x.sq())).div(n).add(lam.mul(dot(w,w))),res:absmax(r.map((x,i)=>x.add(qq[i])))}}
  function gradient(d){let w=b.map((x,i)=>x.add(d[i])),res=rr.map((x,i)=>x.add(dot(P[i],d)));return w.map((v,j)=>two.mul(sum(P.map((p,i)=>p[j].mul(res[i]))).div(n).add(lam.mul(v))))}
  function accept(d,tau=null){let v=vals(d);return v.p.cmp(eps)<=0&&v.q.cmp(eps)<=0&&v.cost.cmp(cap)<=0&&(tau===null||v.res.cmp(tau)<=0)}
  return {m,P,Q,b,r,rr,lam,n,J,cap,B,eps,eta,R:absmax(r),vals,gradient,accept}
}
function intervals(e){
  let lim=e.B,peak=absmax([...e.P,...e.Q].map(v=>v[0]));if(peak.cmp(zero)>0)lim=min(lim,e.eps.div(peak));
  let lo=lim.neg(),hi=lim;
  // Zero is feasible; bracket each endpoint by exact feasibility bisection.
  function root(edge){if(e.accept([edge]))return {inside:edge,outside:edge};let inside=zero,outside=edge;for(let i=0;i<85;i++){let mid=inside.add(outside).div(two);if(e.accept([mid]))inside=mid;else outside=mid}return {inside,outside}}
  let l=root(lo),h=root(hi);return {inner:[l.inside,h.inside],outer:[l.outside,h.outside]}
}
function residualMinimum(e,ab){
  const [l,h]=ab,lines=[];e.r.forEach((r,i)=>{lines.push([r,e.Q[i][0]],[r.neg(),e.Q[i][0].neg()])});
  const f=d=>lines.reduce((s,p)=>max(s,p[0].add(p[1].mul(d))),zero);let best=min(f(l),f(h));
  for(let i=0;i<lines.length;i++)for(let j=i+1;j<lines.length;j++){let [a,b]=lines[i],[c,d]=lines[j];if(b.cmp(d)===0)continue;let x=c.sub(a).div(b.sub(d));if(x.cmp(l)>=0&&x.cmp(h)<=0)best=min(best,f(x))}
  return best
}
function clip(e,ab,tau){
  let [l,h]=ab;for(let i=0;i<e.r.length;i++){let q=e.Q[i][0],r=e.r[i];if(q.cmp(zero)===0){if(r.abs().cmp(tau)>0)return null;continue}
    let p=tau.neg().sub(r).div(q),z=tau.sub(r).div(q);l=max(l,min(p,z));h=min(h,max(p,z));if(l.cmp(h)>0)return null}
  return [l,h]
}
function signStatus(e,inner,outer,gamma){
  if(e.b[0].cmp(zero)===0)return {status:"UNRESOLVED",reason:"Zero nominal coefficient"};
  if(!outer)return {status:"WITHHELD",reason:"Joint set is empty"};
  if(!inner)return {status:"UNRESOLVED",reason:"No certified feasible witness"};
  let pos=e.b[0].cmp(zero)>0,fn=x=>pos?e.b[0].add(x):e.b[0].add(x).neg(),l=fn(outer[pos?0:1]),u=fn(inner[pos?0:1]);
  return {status:l.cmp(zero)>0?"PROTECTED":u.cmp(gamma.mul(e.b[0].abs()).neg())<=0?"REVERSIBLE":"UNRESOLVED",l,u}
}
export function scalarAudit(model,epsilon,eta,tau,gamma=".001"){
  let e=exact(model,epsilon,eta),t=decimal(tau),g=decimal(gamma);if(e.b.length!==1)throw Error("Interactive solver accepts exactly one coefficient.");if(e.Q.length>30||e.P.length>100)throw Error("Interactive limit: 100 training and 30 audit rows.");if(t.cmp(zero)<0||g.cmp(zero)<=0)throw Error("Tau must be nonnegative, gamma positive.");
  let C=intervals(e),l=residualMinimum(e,C.outer),u=residualMinimum(e,C.inner),M=[t.sub(u),t.sub(l)],D={inner:clip(e,C.inner,t),outer:clip(e,C.outer,t)};
  let status=M[0].cmp(zero)>=0?"NONEMPTY":M[1].cmp(zero)<0?"EMPTY":"UNRESOLVED";
  let p=signStatus(e,C.inner,C.outer,g),d=status==="EMPTY"?{status:"WITHHELD"}:status==="UNRESOLVED"?{status:"UNRESOLVED"}:signStatus(e,D.inner,D.outer,g);
  return {C,D,threshold:[l,u],M,status,p,d,R:e.R,floor:max(zero,e.R.sub(e.eps)),nominal:e.b[0]}
}
async function fingerprint(model){
  if(!globalThis.crypto?.subtle)throw Error("SHA-256 requires HTTPS or localhost.");
  let arrays=[model.P,model.Q,model.beta,model.y,model.a,[model.lam]],parts=[],enc=new TextEncoder();
  for(let ar of arrays){let matrix=Array.isArray(ar[0]),shape=matrix?"("+ar.length+", "+ar[0].length+")":"("+ar.length+",)";parts.push(enc.encode(shape));let a=matrix?ar.flat():ar,v=new DataView(new ArrayBuffer(a.length*8));a.forEach((x,i)=>v.setFloat64(i*8,x,true));parts.push(new Uint8Array(v.buffer))}
  let b=new Uint8Array(parts.reduce((n,v)=>n+v.length,0)),off=0;for(let p of parts){b.set(p,off);off+=p.length}
  return Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",b)),v=>v.toString(16).padStart(2,"0")).join("")
}
export async function verify(model,c){
  let m=validated(model);if(!c||!["threshold","sign"].includes(c.kind)||c.model_sha256!==await fingerprint(m))throw Error("Certificate/model fingerprint mismatch or unsupported certificate.");
  let e=exact(m,c.epsilon,c.eta),tau=c.tau===null?null:decimal(c.tau),kind=c.kind,j=c.j;
  if(tau!==null&&tau.cmp(zero)<0)throw Error("Negative tau");if(kind==="sign"&&(!Number.isInteger(j)||j<0||j>=m.beta.length||!e.b[j].n))throw Error("Invalid sign index");
  if(kind==="threshold"&&tau!==null)throw Error("Threshold certificate must have null tau");
  if(!Array.isArray(c.delta)||c.delta.length!==m.beta.length||!c.delta.every(x=>typeof x==="number"&&Number.isFinite(x)))throw Error("Invalid witness");
  let d=c.delta.map(binary);if(!e.accept(d,kind==="sign"?tau:null))throw Error("Primal witness fails exact constraints");
  const p=m.beta.length,B=[...e.P,...e.P.map(a=>a.map(x=>x.neg())),...e.Q,...e.Q.map(a=>a.map(x=>x.neg()))];
  let A=B.map(v=>kind==="threshold"?[...v,zero]:v),h=B.map(()=>e.eps),v=Array(p+(kind==="threshold"?1:0)).fill(zero),constant=zero;
  if(kind==="threshold"){
    A.push(...e.Q.map(q=>[...q,one.neg()]),...e.Q.map(q=>[...q.map(x=>x.neg()),one.neg()]));
    h.push(...e.r.map(x=>x.neg()),...e.r);v[p]=one
  }else{
    v[j]=e.b[j].n>0n?one:one.neg();constant=e.b[j].abs();
    if(tau!==null){A.push(...e.Q,...e.Q.map(q=>q.map(x=>x.neg())));h.push(...e.r.map(r=>tau.sub(r)),...e.r.map(r=>tau.add(r)))}
  }
  let upper=kind==="threshold"?e.vals(d).res:constant.add(dot(v,d));
  if(!c.dual||!Array.isArray(c.dual.mu)||!Array.isArray(c.dual.trial)||c.dual.trial.length!==p||!c.dual.trial.every(x=>typeof x==="number"&&Number.isFinite(x)))throw Error("Invalid dual trial");
  let rho=decimal(c.dual.rho),trial=c.dual.trial.map(binary),hh=zero,seen=new Set();
  if(rho.cmp(zero)<0)throw Error("Negative ridge multiplier");
  for(let row of c.dual.mu){if(!Array.isArray(row)||row.length!==2)throw Error("Invalid multiplier row");let [i,w]=row;w=decimal(w);if(!Number.isInteger(i)||i<0||i>=h.length||seen.has(i)||w.cmp(zero)<0)throw Error("Invalid sparse multiplier");seen.add(i);hh=hh.add(w.mul(h[i]));v=v.map((x,k)=>x.add(w.mul(A[i][k])))}
  if(kind==="threshold"&&v[p].cmp(zero)<0)throw Error("Negative epigraph coefficient");v=v.slice(0,p);
  let low=constant.sub(hh).sub(e.B.mul(sum(v.map(x=>x.abs())))).sub(rho.mul(e.cap));
  if(rho.cmp(zero)>0){
    let g=e.gradient(trial).map((w,k)=>v[k].add(rho.mul(w))),lag=constant.sub(hh).add(dot(v,trial)).add(rho.mul(e.vals(trial).cost.sub(e.cap)));
    low=max(low,lag.sub(dot(g,g).div(four.mul(rho).mul(e.lam))))
  }
  if(kind==="threshold"){low=max(max(zero,e.R.sub(e.eps)),low);if(e.J.n===0n)low=e.R}
  if(low.cmp(upper)>0||low.cmp(decimal(c.lower_exact))!==0||upper.cmp(decimal(c.upper_exact))!==0)throw Error("Exact bounds do not match certificate.");
  return {lower:low,upper,kind,j,beta:kind==="sign"?e.b[j]:null,fingerprint:c.model_sha256}
}
