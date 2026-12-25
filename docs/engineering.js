export function coreProbability(N,m,k){
  if(![N,m,k].every(Number.isSafeInteger)||N<1||m<0||m>N||k<1||k>N||k>10000)throw Error('Enter integer row counts with 1 ≤ core ≤ record and 0 ≤ sample ≤ record.');
  if(m<k)return 0;
  let p=1;for(let i=0;i<k;i++)p*=(m-i)/(N-i);return p;
}
export function decide(gate,effect){
  if(gate==='EMPTY')return 'WITHHOLD_REVIEW';
  if(gate==='UNRESOLVED')return 'ABSTAIN_NUMERICAL';
  if(gate!=='NONEMPTY')throw Error('Invalid gate');
  if(['POSITIVE','NEGATIVE'].includes(effect))return 'REPORT_CONDITIONAL';
  if(effect==='REVERSIBLE')return 'WITHHOLD_DIRECTION';
  if(effect==='OUT_OF_SUPPORT')return 'ABSTAIN_SUPPORT';
  return 'ABSTAIN_NUMERICAL';
}
const LABEL={WITHHOLD_REVIEW:'Withhold; review measurements, model and envelope',REPORT_CONDITIONAL:'Report direction conditionally',WITHHOLD_DIRECTION:'Withhold direction: opposite witnesses',ABSTAIN_NUMERICAL:'Abstain: numerical evidence inconclusive',ABSTAIN_SUPPORT:'Abstain: endpoint outside operational support'};
export function selectCase(data,domain,fold,family){
 const a=data.cases.filter(x=>x.domain===domain&&x.fold===Number(fold)&&x.family===family);
 if(a.length!==1)throw Error('No unique matching audit case');return a[0];
}
function tr(values){let r=document.createElement('tr');for(const v of values){const c=document.createElement('td');c.textContent=String(v);r.append(c)}return r;}
function fmt(n){return Number.isFinite(n)?n.toFixed(4):'—';}
async function mount(){
 const el=id=>document.getElementById(id);
 function risk(){try{const p=coreProbability(+el('N').value,+el('m').value,+el('k').value);el('risk').textContent='Known-core coverage ≈ '+(100*p).toPrecision(6)+'%; missing this core ≈ '+(100*(1-p)).toPrecision(6)+'%. Not the entire detection probability.'}catch(e){el('risk').textContent=e.message}}
 for(const id of ['N','m','k'])el(id).addEventListener('input',risk);risk();
 try{
 const res=await fetch('engineering_summary.json');if(!res.ok)throw Error('Cannot load audit aggregates');const data=await res.json();
 function render(){
   const c=selectCase(data,el('domain').value,el('fold').value,el('family').value);
   el('caseInfo').textContent=c.audit_rows+' full rows / '+c.grid_rows+' grid rows; NRMSE '+fmt(c.nrmse)+'; '+c.p+' frozen coefficients.';
   el('gates').replaceChildren(...[0,1].map(i=>tr([i===0?'95th percentile':'Maximum',fmt(c.tau[i]),c.states.grid.gates[i],c.states.full.gates[i],c.singleton_bounds[i].mandatory_singletons])));
   el('thresholds').textContent='Certified threshold brackets: grid ['+fmt(c.states.grid.threshold_lower)+', '+fmt(c.states.grid.threshold_upper)+']; full ['+fmt(c.states.full.threshold_lower)+', '+fmt(c.states.full.threshold_upper)+'].';
   const ee=c.effects.filter(e=>e.scope==='full');
   el('effects').replaceChildren(...ee.map(e=>{const grid=c.effects.find(v=>v.scope==='grid'&&v.feature===e.feature);const train=c.training_only.find(v=>v.feature===e.feature);return tr([e.feature,train?.status??'Not evaluated',grid?.status??'Not evaluated',e.status,e.lower===undefined?'—':'['+fmt(e.lower)+', '+fmt(e.upper)+']',LABEL[decide(c.states.full.gates[1],e.status)]])}));
   const sparse=c.states.grid.gates.some((g,i)=>g==='NONEMPTY'&&c.states.full.gates[i]==='EMPTY');
   el('guidance').textContent=(sparse?'Sample missed a verified incompatibility. ':'')+'Inspect calibration scale and predictive error; incompatibility alone does not identify a faulty sensor. Do not automatically remove records.';
 }
 for(const id of ['domain','fold','family'])el(id).addEventListener('change',render);render();
 }catch(e){el('err').hidden=false;el('err').textContent=e.message}
}
if(typeof document!=='undefined')mount();
