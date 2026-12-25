const fmt=x=>Number(x).toFixed(5);
export function validate(d){
  if(d.version!=="C10"||d.curves.length!==15||d.variants.length!==24||d.joint.length!==4)throw Error("Invalid C10 data");
  if(d.curves.some(c=>c.gates.length!==14)||d.new_verified!==261||d.reused!==45)throw Error("C10 count mismatch");
  if(d.joint.some(j=>j.status!=="JOINT_ONLY"||j.uncovered_misses!==0||!j.strict_empty))throw Error("Unverified joint result");
  return d;
}
const names={n2:"TSK · 2 rules",n5:"TSK · 5 rules","lam0.0001":"TSK · λ=0.0001","lam0.01":"TSK · λ=0.01"};
const gate=s=>({NONEMPTY:"Compatible",EMPTY:"Incompatible",UNRESOLVED:"Unresolved"}[s]??"Not tested");
function td(s){const e=document.createElement("td");e.textContent=String(s);return e;}
function row(el,values){const tr=document.createElement("tr");for(const v of values)tr.append(td(v));el.append(tr);}
function fill(el,values){el.replaceChildren();for(const [val,txt] of values){const o=document.createElement("option");o.value=val;o.textContent=txt;el.append(o);}}
export function curveRows(d,name){
 const c=d.curves.find(x=>x.case===name);if(!c)throw Error("Unknown cohort");
 return d.curve_totals.map(t=>{const g=c.gates.find(g=>g.alpha===t.alpha&&g.scope==="grid"),f=c.gates.find(g=>g.alpha===t.alpha&&g.scope==="full");return [t.alpha,fmt(f.tau),gate(g.state),gate(f.state), (t.full.NONEMPTY??0)+"/15"]});
}
export function modelRows(d,name){return d.variants.filter(x=>x.case===name).map(x=>[names[x.variant],fmt(x.rmse),...["grid","full","wider","common"].map(k=>gate(x.gates[k]))]);}
export function jointText(j){
 return `${j.case}, ε=${j.eps}: all ${j.eligible_rows.toLocaleString("en-US")} individual rows compatible; ${j.covered_misses}/${j.misses} nonnominal rows covered by ${j.direction_count} checked directions. Full record incompatible. Certified support: ${j.support_size} rows${j.cardinality_minimal?" (cardinality-minimal)":""}; strict lower gap ${fmt(j.margin)} training SD.`;
}
export function mount(d){
 validate(d);
 const $=id=>document.getElementById(id);const c=$("c10Case"),j=$("c10Joint");if(!c||!j)return;
 fill(c,d.curves.map(x=>[x.case,x.case]));c.value="ARTS_1Hz";
 fill(j,d.joint.map((x,i)=>[String(i),x.case+" · ε "+x.eps]));j.value="0";
 $("c10Overview").textContent=`${d.source_cohorts} paired cohorts · ${d.new_model_fits} added fits · ${d.new_verified} new verified decisions · ${d.reused} frozen endpoint decisions reused · zero unresolved.`;
 function update(){
   const data=d.curves.find(x=>x.case===c.value);
   $("c10Envelope").textContent=`${data.rows.toLocaleString("en-US")} held-out rows. Original τ=${fmt(data.tau)}, wider τ=${fmt(data.td)}. ε=0.05, η=0.01.`;
   $("c10Curve").replaceChildren();for(const r of curveRows(d,c.value))row($("c10Curve"),r);
   const r=modelRows(d,c.value);$("c10Variants").replaceChildren();
   for(const v of r)row($("c10Variants"),v);
   $("c10VariantNote").textContent=r.length?"Six locked representative cohorts; four new variants at central budgets.":"Rule-count and ridge-penalty variants not tested for this cohort.";
 }
 function joint(){$("c10JointResult").textContent=jointText(d.joint[Number(j.value)]);}
 c.addEventListener("change",update);j.addEventListener("change",joint);update();joint();
}
if(typeof document!=="undefined"&&document.getElementById("c10Case")){
 fetch("c10_summary.json").then(r=>{if(!r.ok)throw Error("C10 load failed");return r.json()}).then(mount).catch(e=>{document.getElementById("c10Overview").textContent="C10 data unavailable: "+e.message;});
}
