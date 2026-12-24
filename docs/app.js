import {scalarAudit,verify,decimal} from './math.js';
const $=id=>document.getElementById(id);
const presets={
protect:{beta:.125,lam:1,training:"1, 4.25\n1, -3.75",audit:"1, 0.125",eps:.25,eta:.01,tau:.0625,gamma:.001},
conflict:{beta:1,lam:.001,training:"1, 1.001",audit:"1, 0.9895\n1, 1.0105",eps:.01,eta:.01,tau:.01,gamma:.001},
objective:{beta:1,lam:.001,training:"1, 1.001",audit:"1, 0.985\n1, 0.991",eps:.01,eta:.01,tau:.01,gamma:.001}
};
let last=null,curve=[],demo=null;
function setPreset(k){for(let [id,value] of Object.entries(presets[k]))$(id).value=value;$('preset').value=k}
function rows(id){let r=$(id).value.trim().split(/\n+/).map(line=>line.trim().split(/[,\s]+/).map(Number));if(r.some(x=>x.length!==2||x.some(v=>!Number.isFinite(v)||Math.abs(v)>1e6)))throw Error("Enter two finite values per row, between −1,000,000 and 1,000,000.");return r}
function setup(){let tr=rows("training"),au=rows("audit"),beta=Number($("beta").value),lam=Number($("lam").value);
  if(!Number.isFinite(beta)||Math.abs(beta)>1e6||!Number.isFinite(lam)||lam<1e-8||lam>1e6)throw Error("Beta must be finite and lambda between 10⁻⁸ and 10⁶.");
  let inputs=Object.fromEntries(["eps","eta","tau","gamma"].map(k=>[k,$(k).value]));
  if(Object.values(inputs).some(x=>!x||!Number.isFinite(Number(x))||Number(x)>1e6||Number(x)<0))throw Error("Use finite nonnegative budgets no greater than 1,000,000.");
  return {model:{P:tr.map(r=>[r[0]]),Q:au.map(r=>[r[0]]),beta:[beta],y:tr.map(r=>r[1]),a:au.map(r=>r[1]),lam},...inputs}
}
const fmt=x=>{let v=typeof x==="number"?x:x.num();if(!Number.isFinite(v))return "outside display range";if(Math.abs(v)<1e-10&&v!==0)return v.toExponential(3);return Number(v.toPrecision(8)).toString()};
function range(x){if(!x)return "∅";return x[0].cmp(x[1])===0?fmt(x[0]):"["+fmt(x[0])+", "+fmt(x[1])+"]"}
function valStatus(el,v){el.textContent=v;el.className="status "+(["NONEMPTY","PROTECTED","VERIFIED"].includes(v)?"good":["EMPTY","WITHHELD","REJECTED"].includes(v)?"bad":v==="UNRESOLVED"||v==="REVERSIBLE"?"warn":"")}
function decisionText(d){return d.l?("Minimum signed coefficient: "+range([d.l,d.u])):d.reason||"No sign claim is admitted."}
function run(){
  $("exploreError").hidden=true;
  try{
    let s=setup(),a=scalarAudit(s.model,s.eps,s.eta,s.tau,s.gamma);last={input:s,a};valStatus($("gate"),a.status);$("threshold").textContent=range(a.threshold);$("margin").textContent=range(a.M);
    valStatus($("pStatus"),a.p.status);valStatus($("dStatus"),a.d.status);$("pDetail").textContent=decisionText(a.p);$("dDetail").textContent=decisionText(a.d);
    $("explanation").textContent=a.status==="EMPTY"?"The measurement-conditioned set is certified empty. A coefficient sign must not be reported by vacuity.":a.status==="UNRESOLVED"?"The exact enclosures do not resolve feasibility. No joint sign is reported.":a.p.status==="REVERSIBLE"&&a.d.status==="PROTECTED"?"A reversal is feasible before conditioning. After adding the measurement envelope, every admitted coefficient has its original sign.": "A nonempty joint set is certified. Sign protection and reversibility are checked on the respective sets.";
    $("rangeText").textContent="Prediction-only coefficient outer bounds "+range(a.C.outer.map(v=>v.add(a.nominal)))+"; joint outer bounds "+range(a.D.outer?.map(v=>v.add(a.nominal)))+".";
    let maxE=Math.max(Number(s.eps)*2,.02),n=s.model.Q.length>10?7:15;curve=[];
    for(let i=0;i<n;i++){let ep=maxE*i/(n-1),r=scalarAudit(s.model,String(ep),s.eta,s.tau,s.gamma);curve.push({x:ep,lo:r.M[0].num(),hi:r.M[1].num()})}
    drawAll()
  }catch(e){$("exploreError").textContent=e.message;$("exploreError").hidden=false;last=null;curve=[];["threshold","margin"].forEach(id=>$(id).textContent="—");["gate","pStatus","dStatus"].forEach(id=>valStatus($(id),"—"));$("pDetail").textContent="";$("dDetail").textContent="";$("explanation").textContent="";$("rangeText").textContent="";drawAll()}
}
function canvas(id){let el=$(id),d=devicePixelRatio||1,w=el.clientWidth,h=el.clientHeight;el.width=w*d;el.height=h*d;let c=el.getContext("2d");c.scale(d,d);c.clearRect(0,0,w,h);c.font="11px system-ui";c.fillStyle="#5a7184";return {c,w,h}}
function line(c,x0,y0,x1,y1,color,width=1,dash=[]){c.strokeStyle=color;c.lineWidth=width;c.setLineDash(dash);c.beginPath();c.moveTo(x0,y0);c.lineTo(x1,y1);c.stroke();c.setLineDash([])}
function dot(c,x,y,color){c.fillStyle=color;c.beginPath();c.arc(x,y,4,0,2*Math.PI);c.fill()}
function drawIntervals(){let {c,w,h}=canvas("intervalPlot");if(!last||w<40)return;let a=last.a,C=a.C.outer.map(x=>x.add(a.nominal).num()),D=a.D.outer?.map(x=>x.add(a.nominal).num()),nom=a.nominal.num();
  let lo=Math.min(0,nom,...C,...(D||[])),hi=Math.max(0,nom,...C,...(D||[])),span=hi-lo||1;lo-=span*.09;hi+=span*.09;
  let l=72,r=w-17,xf=x=>l+(x-lo)/(hi-lo)*(r-l);let rows=[46,95,140];
  for(let i=0;i<5;i++){let x=lo+(hi-lo)*i/4;line(c,xf(x),22,xf(x),153,"#e1e9ef");c.fillStyle="#5a7184";c.textAlign="center";c.fillText(fmt(x),xf(x),173)}
  line(c,xf(0),15,xf(0),153,"#8797a4",1.2,[4,4]);c.textAlign="left";c.fillText("Nominal",4,rows[0]+4);c.fillText("C",4,rows[1]+4);c.fillText("D",4,rows[2]+4);
  dot(c,xf(nom),rows[0],"#203e56");
  for(let [v,y,color] of [[C,rows[1],"#1264a3"],[D,rows[2],"#159779"]]){if(v){line(c,xf(v[0]),y,xf(v[1]),y,color,7);dot(c,xf(v[0]),y,color);dot(c,xf(v[1]),y,color)}else{c.fillStyle="#b04139";c.fillText("Empty",l,y+4)}}
}
function drawCurve(){let {c,w,h}=canvas("curvePlot");if(!curve.length||w<50)return;let l=59,r=w-18,t=15,b=h-35,minY=Math.min(0,...curve.map(x=>x.lo)),maxY=Math.max(0,...curve.map(x=>x.hi)),span=maxY-minY||1;minY-=.09*span;maxY+=.09*span;let maxX=curve.at(-1).x,xf=x=>l+x/maxX*(r-l),yf=y=>b-(y-minY)/(maxY-minY)*(b-t);
  for(let i=0;i<5;i++){let y=minY+(maxY-minY)*i/4;line(c,l,yf(y),r,yf(y),"#e1e9ef");c.fillStyle="#5a7184";c.textAlign="right";c.fillText(fmt(y),l-6,yf(y)+4)}
  for(let i=0;i<5;i++){let x=maxX*i/4;c.fillStyle="#5a7184";c.textAlign="center";c.fillText(fmt(x),xf(x),b+17)}
  line(c,l,yf(0),r,yf(0),"#748c9b",1.3,[4,4]);
  for(let i=1;i<curve.length;i++){let a=curve[i-1],z=curve[i];line(c,xf(a.x),yf((a.lo+a.hi)/2),xf(z.x),yf((z.lo+z.hi)/2),"#1264a3",2.4)}
  for(let a of curve)dot(c,xf(a.x),yf((a.lo+a.hi)/2),"#1264a3");
  c.fillStyle="#5a7184";c.textAlign="center";c.fillText("Prediction budget ε",w/2,h-3)
}
function drawAll(){drawIntervals();drawCurve()}
function asJSON(x){if(x&&typeof x.str==="function")return x.str();if(Array.isArray(x))return x.map(asJSON);if(x&&typeof x==="object")return Object.fromEntries(Object.entries(x).map(([k,v])=>[k,asJSON(v)]));return x}
function save(){if(!last)return;let data={scope:"Scalar exact-rational browser audit; not a Python certificate",input:last.input,result:asJSON(last.a)},a=document.createElement("a"),url=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:"application/json"}));a.href=url;a.download="MCSA_scalar_audit.json";a.click();setTimeout(()=>URL.revokeObjectURL(url),500)}
function tab(which){for(const id of ["archive","explore","verify","external","transfer"]){const active=id===which;$(id).hidden=!active;$(id+"Tab").classList.toggle("active",active);$(id+"Tab").setAttribute("aria-selected",String(active))}if(which==="explore")requestAnimationFrame(drawAll);if(which==="external")loadExternal();if(which==="transfer")loadC06();if(which==="archive")load7()}
let externalData=null;
async function loadExternal(){try{if(!externalData){let response=await fetch("external_summary.json");if(!response.ok)throw Error("Benchmark summary unavailable");externalData=await response.json()}showExternal()}catch(e){$("externalError").hidden=false;$("externalError").textContent=e.message}}
function addText(parent,tag,value,cls){let node=document.createElement(tag);node.textContent=value;if(cls)node.className=cls;parent.append(node);return node}
function showExternal(){let d=externalData,eps=Number($("extEps").value),rows=d.rows.filter(r=>r.epsilon===eps);
$("extRecords").textContent=d.records;$("extSamples").textContent=d.sampled.toLocaleString()+" sampled / "+d.native.toLocaleString()+" original readings";
$("extGates").textContent=d.nonempty+" / "+d.gates;$("extEmpty").textContent=d.empty+" certified empty across the three budgets";
$("extWithheld").textContent=d.withheld+" / "+d.signs;$("extProtected").textContent=d.withheld_protected+" previously protected";
$("extChecks").textContent=d.replays+" exact certificate replays and "+d.saturation_ceiling_checks+" saturation-ceiling checks. Pairwise bound did not improve the scalar floor on these 27 primary cells.";
const body=$("extRows"),bars=$("extBars");body.replaceChildren();bars.replaceChildren();let max=Math.max(1,...rows.map(r=>Math.abs(r.margin[0])));
for(let r of rows){let tr=document.createElement("tr");body.append(tr);for(let v of [r.k,r.v,r.tau.toFixed(3),r.threshold[0].toFixed(3),r.margin[0].toFixed(3),r.status,r.nrmse.toFixed(3)])addText(tr,"td",v,v===r.status?(r.status==="EMPTY"?"gate-empty":"gate-ok"):"");
 let line=addText(bars,"div","", "ext-bar-row");addText(line,"span",r.k+" / "+r.v,"ext-bar-label");let track=addText(line,"div","","ext-bar-track");let bar=addText(track,"div","","ext-bar "+(r.margin[0]<0?"negative":"positive"));let width=Math.abs(r.margin[0])/max*50;bar.style.width=width+"%";bar.style.left=(r.margin[0]<0?50-width:50)+"%";addText(line,"strong",r.margin[0].toFixed(3),"ext-value");}
let events=$("extRepair");events.replaceChildren();for(let r of rows.filter(r=>r.saturation_status==="EMPTY"||r.repair_bracket)){let a=addText(events,"div","","repair-card");addText(a,"h4",r.k+" N/m · "+r.v+" µm/s");if(r.saturation_status==="EMPTY"){addText(a,"strong","No finite ε repairs the gate","gate-empty");addText(a,"p","Saturated τ* ≥ "+(Math.floor(r.saturation_threshold[0]*1e6)/1e6).toFixed(6)+" > τ ≈ "+r.tau.toFixed(6)+".")}else{addText(a,"strong","Certified repair bracket","gate-ok");addText(a,"p",(Math.floor(r.repair_bracket[0]*1e6)/1e6).toFixed(6)+" < εmin ≤ "+(Math.ceil(r.repair_bracket[1]*1e6)/1e6).toFixed(6)+".")}}
}
async function loadDemo(kind){try{demo??=await (await fetch("demo.json")).json();$("modelJson").value=JSON.stringify(demo.model,null,2);$("certJson").value=JSON.stringify(demo[kind],null,2);await replay()}catch(e){valStatus($("verifyStatus"),"REJECTED");$("verifyMessage").textContent=e.message}}
async function replay(){valStatus($("verifyStatus"),"CHECKING");$("verifyMessage").textContent="Checking represented inputs and exact certificate bounds…";["vl","vu","fingerprint"].forEach(id=>$(id).textContent="—");
 try{let m=JSON.parse($("modelJson").value),cert=JSON.parse($("certJson").value);if(cert.certificate)cert=cert.certificate;let r=await verify(m,cert);valStatus($("verifyStatus"),"VERIFIED");$("verifyMessage").textContent="The primal witness and both exact bounds were verified successfully."; $("vl").textContent=fmt(r.lower)+" (exact: "+r.lower.str()+")";$("vu").textContent=fmt(r.upper)+" (exact: "+r.upper.str()+")";$("fingerprint").textContent=r.fingerprint}
 catch(e){valStatus($("verifyStatus"),"REJECTED");$("verifyMessage").textContent=e.message}}
$("preset").addEventListener("change",e=>{if(e.target.value!=="custom"){setPreset(e.target.value);run()}});
for(let id of ["beta","lam","training","audit","eps","eta","tau","gamma"])$(id).addEventListener("input",()=>$("preset").value="custom");
$("run").onclick=run;$("reset").onclick=()=>{setPreset("protect");run()};$("download").onclick=save;
$("exploreTab").onclick=()=>tab("explore");$("verifyTab").onclick=()=>tab("verify");$("externalTab").onclick=()=>tab("external");$("extEps").onchange=()=>{if(externalData)showExternal()};
$("demoThreshold").onclick=()=>loadDemo("threshold");$("demoSign").onclick=()=>loadDemo("joint");$("demoReversal").onclick=()=>loadDemo("prediction");$("verifyRun").onclick=replay;
$("loadJson").onchange=async e=>{try{let o=JSON.parse(await e.target.files[0].text());if(o.model&&o.certificate){$("modelJson").value=JSON.stringify(o.model,null,2);$("certJson").value=JSON.stringify(o.certificate,null,2)}else{$("certJson").value=JSON.stringify(o,null,2)}}catch(err){valStatus($("verifyStatus"),"REJECTED");$("verifyMessage").textContent=err.message}};
window.addEventListener("resize",()=>{if(!$("explore").hidden)drawAll()});setPreset("protect");run();

let c06Data=null;
async function loadC06(){try{if(!c06Data){const r=await fetch("c06_summary.json");if(!r.ok)throw Error("C06 summary unavailable");c06Data=await r.json()}showC06()}catch(e){$("c06Error").textContent=e.message;$("c06Error").hidden=false}}
function showC06(){const family=$("c06Dataset").value,eps=Number($("c06Eps").value),h=String(Number($("c06H").value));const d=c06Data.dataset_summary.find(x=>x.dataset===family),rows=c06Data.rows.filter(x=>x.dataset===family&&x.eps===eps);$("c06Samples").textContent=d.sampled.toLocaleString()+" / "+d.native.toLocaleString();$("c06Robust").textContent=rows.filter(x=>x.boxes[h]==="ROBUST_COMMON").length+" / "+rows.length;$("c06Empty").textContent=rows.filter(x=>x.boxes[h]==="UNIVERSALLY_EMPTY").length+" / "+rows.length;
const body=$("c06Rows");body.replaceChildren();for(const x of rows){let tr=document.createElement("tr");body.append(tr);for(const [j,v] of [x.fold,x.tau.toFixed(4),x.threshold[0].toFixed(4),x.margin[0].toFixed(4),x.gate,x.boxes[h]].entries())addText(tr,"td",v,j===5?(v==="ROBUST_COMMON"?"gate-ok":v==="UNIVERSALLY_EMPTY"?"gate-empty":""):"")}
$("c06Sign").textContent=d.robust_signs?"Central ε=.05, h=.05: "+(d.robust_signs.UNIVERSAL_PROTECTION||0)+" universal protections; "+(d.robust_signs.UNIVERSAL_REVERSAL_WITNESS||0)+" common reversal witnesses; "+(d.robust_signs.NOT_CERTIFIED||0)+" not certified, of "+d.central_signs+" sign requests.":"Lyon: only threshold-box retrospective analysis; universal signs not tested.";
$("c06Model").textContent=d.nrmse?"Mean held-out normalized RMSE: TSK "+d.nrmse.tsk.toFixed(4)+", linear ridge "+d.nrmse.ridge.toFixed(4)+", Extra-Trees "+d.nrmse.extra_trees.toFixed(4)+".":"See Lyon tab for predictive comparators.";}
$("transferTab").onclick=()=>tab("transfer");for(const id of ["c06Dataset","c06Eps","c06H"])$(id).onchange=()=>{if(c06Data)showC06()};

import {hitProbability} from './sampling.js';
let data7=null,current7=null;
const number7=n=>n.toLocaleString('en-US'),sources7=['Silverbox','Lyon','DaRUS','NASA','EMPS'];
const pct7=p=>p>0&&p<.00001?(100*p).toExponential(2)+'%':p<1&&p>.999999?'>99.9999%':(100*p).toFixed(3)+'%';
function label7(r){
 if(r.family==='Lyon')return r.label+' (N/m, µm/s)';
 if(r.family==='Silverbox')return r.fold==='S0'?'S0 · Ramped input':'S1 · Second record';
 if(r.family==='EMPS')return r.fold==='E0'?'E0 · First pulse half':'E1 · Second pulse half';
 if(r.family==='NASA')return r.fold+' · '+[50.8,101.6,152.4,228.6,304.8,25.4][Number(r.fold[1])]+' mm chord';
 return r.fold+' · '+r.strata+' sweeps';
}
function updateSize7(){
 const r=current7,el=$('size7'),s=Number(el.value),n=Math.min(...r.lengths);
 el.max=String(n);
 if(!Number.isInteger(s)||s<1||s>n){$('chance7').textContent='Use 1 to '+number7(n);$('fill7').style.width='0%';return}
 const x=hitProbability(r.lengths,r.excluded,s);
 $('chance7').textContent=pct7(x);$('fill7').style.width=x*100+'%';
}
function choose7(){
 const el=$('fold7');el.replaceChildren();
 const a=data7.rows.filter(r=>r.family===$('source7').value&&r.eps===.05);
 for(const r of a){const o=addText(el,'option',label7(r));o.value=r.fold}
 el.value=a[0].fold;show7();
}
function show7(){
 const rows=data7.rows.filter(r=>r.eps===Number($('eps7').value));
 const r=rows.find(x=>x.fold===$('fold7').value);
 if(!r)throw Error('Select a record and a budget.');
 current7=r;$('loaded7').hidden=false;$('error7').hidden=true;
 const cards=$('steps7');cards.replaceChildren();
 for(const [label,st,n,threshold,text] of [
  ['Fixed grid',r.sparse,r.sparse_rows,r.tau,number7(r.grid_misses)+' nominal misses'],
  ['Full record',r.full,r.full_rows,r.tau,number7(r.mandatory)+' individually incompatible rows'],
  ['Full record · recalibrated',r.recal,r.full_rows,r.dense_tau,number7(r.recal_mandatory)+' individually incompatible rows']
 ]){
  const item=addText(cards,'article','','card result7');addText(item,'h3',label);
  addText(item,'strong',st==='EMPTY'?'Incompatible':'Feasible',st==='EMPTY'?'gate-empty':'gate-ok');
  addText(item,'p',number7(n)+' rows · τ = '+threshold.toPrecision(5));
  addText(item,'small',text);
 }
 let sign='Coefficient signs were audited at ε = 0.05 only.';
 if(r.eps===.05){
  const msg=stage=>r[stage+'_withheld']?r[stage+'_withheld']+' withheld':r[stage+'_protected']+' protected, '+r[stage+'_reversible']+' reversible';
  sign='Grid — '+msg('sparse')+'. Full record — '+msg('full')+'.';
  if(r.full==='EMPTY')sign+=' No sign inference is available on an empty set.';
 }
 $('sign7').textContent=sign;
 const range=$('range7');range.replaceChildren();
 for(const [k,lab] of [['srs','Random without replacement'],['phase','Random circular shift']]){
  const line=addText(range,'div','','range7head');addText(line,'span',lab);
  const lo=r[k+'_lo'],hi=r[k+'_hi'];
  addText(line,'strong',r[k+'_exact']?pct7(lo):pct7(lo)+' – '+pct7(hi));
  const track=addText(range,'div','','bar7');
  const mark=addText(track,'div','','interval7');mark.style.left=lo*100+'%';mark.style.width=Math.max(0,(hi-lo)*100)+'%';
  if(r[k+'_exact'])mark.className+=' point7';
 }
 $('mode7').textContent=r.full==='EMPTY'?'A feasible sample would miss full-record incompatibility. Bars use finite counts, not confidence intervals.':'A common candidate fits all rows, so every subset is feasible under this same envelope.';
 $('hit7').textContent=number7(r.mandatory)+' of '+number7(r.full_rows)+' rows individually rule out feasibility. Sample without replacement in each of '+r.strata+' group'+(r.strata!==1?'s.':'.');
 $('detail7').textContent=r.sample95?'At least '+number7(r.sample95)+' rows per group give a 95% chance of hitting one of these rows.':'No single-row conflict was found. This check alone cannot establish feasibility.';
 $('set957').disabled=!r.sample95;$('size7').value='128';updateSize7();
 const changed=rows.filter(x=>x.sparse==='NONEMPTY'&&x.full==='EMPTY').length;
 $('group7').textContent=changed+' of '+rows.filter(x=>x.sparse==='NONEMPTY').length+' feasible grids lose compatibility at ε = '+r.eps.toFixed(2)+'. Rotations overlap.';
 const body=$('table7');body.replaceChildren();
 for(const f of sources7){
  const sub=rows.filter(v=>v.family===f),tr=addText(body,'tr','');
  const count=k=>sub.filter(v=>v[k]==='NONEMPTY').length;
  const total=sub.reduce((sum,v)=>sum+v.full_rows,0);
  for(const val of [f,number7(total),count('sparse')+' / '+sub.length,count('full')+' / '+sub.length,count('sparse')-count('full'),count('recal')+' / '+sub.length])addText(tr,'td',String(val));
 }
}
async function load7(){
 try{
  if(!data7){const resp=await fetch('c07_summary.json');if(!resp.ok)throw Error('Study summary unavailable.');data7=await resp.json();if(data7.rows.length!==66)throw Error('Incomplete study summary.');choose7()}
  else show7()
 }catch(err){$('error7').hidden=false;$('error7').textContent=err.message}
}
$('archiveTab').onclick=()=>tab('archive');
$('source7').onchange=()=>{if(data7)choose7()};
$('fold7').onchange=$('eps7').onchange=()=>{if(data7)show7()};
$('size7').oninput=()=>{if(current7)updateSize7()};
$('set957').onclick=()=>{if(current7?.sample95){$('size7').value=String(current7.sample95);updateSize7()}};
load7();
