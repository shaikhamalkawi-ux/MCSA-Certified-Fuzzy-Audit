export function coreProbability(N,m,k){
  if(![N,m,k].every(Number.isSafeInteger)||N>100000000||N<1||m<0||m>N||k<1||k>N||k>10000)throw Error('Enter integer row counts with 1 ≤ core ≤ record and 0 ≤ sample ≤ record.');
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
 function risk(){try{const p=coreProbability(...['N','m','k'].map(k=>el(k).value===''?NaN:+el(k).value));const coverage=p===0 && +el('m').value>=+el('k').value?'below display precision':(100*p).toPrecision(6)+'%';el('risk').textContent='Known-core coverage ≈ '+coverage+'. Chance of missing this core ≈ '+(100*(1-p)).toPrecision(6)+'%.'}catch(e){el('risk').textContent=e.message}}
 for(const id of ['N','m','k'])el(id).addEventListener('input',risk);risk();
 try{
 const res=await fetch('engineering_summary.json');if(!res.ok)throw Error('Cannot load audit aggregates');const data=await res.json();
 function render(){
   const c=selectCase(data,el('domain').value,el('fold').value,el('family').value);
   el('caseInfo').textContent=['domain','fold','family'].map(id=>el(id).selectedOptions[0].textContent).join(' · ')+' · '+c.audit_rows+' full rows / '+c.grid_rows+' grid rows · NRMSE '+fmt(c.nrmse)+' · '+c.p+' frozen coefficients.';
   el('gates').replaceChildren(...[0,1].map(i=>tr([i===0?'95th percentile':'Maximum',fmt(c.tau[i]),c.states.grid.gates[i],c.states.full.gates[i],c.singleton_bounds[i].mandatory_singletons])));
   el('thresholds').textContent='Rounded threshold bounds for the grid ['+fmt(c.states.grid.threshold_lower)+', '+fmt(c.states.grid.threshold_upper)+'] and full record ['+fmt(c.states.full.threshold_lower)+', '+fmt(c.states.full.threshold_upper)+'].';
   const ee=c.effects.filter(e=>e.scope==='full');
   el('effects').replaceChildren(...ee.map(e=>{const grid=c.effects.find(v=>v.scope==='grid'&&v.feature===e.feature);const train=c.training_only.find(v=>v.feature===e.feature);return tr([e.feature,train?.status??'Not evaluated',grid?.status??'Not evaluated',e.status,e.lower===undefined?'—':'['+fmt(e.lower)+', '+fmt(e.upper)+']',e.status==='UNRESOLVED' && c.domain==='hydraulic' && c.fold===4 && c.family==='affine' && e.feature==='pressure_bar'?'Reversible after witness recheck':LABEL[decide(c.states.full.gates[1],e.status)]])}));
   const sparse=c.states.grid.gates.some((g,i)=>g==='NONEMPTY'&&c.states.full.gates[i]==='EMPTY');
   el('guidance').textContent=(sparse?'Sample missed a verified incompatibility. ':'')+'Inspect calibration scale and predictive error. Incompatibility alone cannot identify a faulty sensor. Review anomalous records individually.';
 }
 for(const id of ['domain','fold','family'])el(id).addEventListener('change',()=>queueMicrotask(render));render();
 }catch(e){el('err').hidden=false;el('err').textContent=e.message}
}
if(typeof document!=='undefined')mount();

function metrics(target,entries){
  const cards=entries.map(([label,value])=>{
    const box=document.createElement('div'),name=document.createElement('dt'),count=document.createElement('dd');
    name.textContent=label;count.textContent=value;box.append(name,count);
    return box;
  });
  document.getElementById(target).replaceChildren(...cards);
}

async function showSummary(file,output,controls,render){
  const el=id=>document.getElementById(id);
  try{
    const response=await fetch(file+'.json');
    if(!response.ok)throw Error('missing file');
    const data=await response.json();
    const update=()=>render(data,el);
    update();
    for(const id of controls)el(id).addEventListener('change',update);
  }catch{
    el(output).textContent='Could not display '+file+'.json. Serve the full docs directory through a local web server or reopen the hosted app.';
  }
}

if(typeof document!=='undefined'){
  for(const div of document.querySelectorAll('.table-scroll')){
    div.tabIndex=0;
    div.setAttribute('role','region');
    div.setAttribute('aria-label',div.querySelector('th').textContent+' table');
  }
  showSummary('cascade_summary','screenNote',['screenBudget'],({totals},el)=>{
    const a=totals[el('screenBudget').value];
    metrics('screenCards',[
      ['Decided early',(a.early_empty+a.early_nonempty)+' / '+a.decisions],
      ['Early incompatible',a.early_empty],['Early compatible',a.early_nonempty],['Deferred',a.deferred]
    ]);
    el('screenNote').textContent='The solver identified '+(a.final_empty-a.early_empty)+' additional incompatibilities. Across '+a.decisions+' checks, '+a.final_empty+' were incompatible and '+a.unresolved+' remained unresolved. These counts concern compatibility alone.';
  });
  showSummary('pv_pad2','padNotes',[],({population:p,gates:g,effects:e},el)=>{
    const periods=['Jan–Mar 2024','Apr–Jun 2024','Jul–Sep 2024','Oct–Dec 2024','Jan–Apr 2025'];
    const groups=[p.primary,p.added,p.lost,p.all];
    el('padRows').replaceChildren(...periods.map((v,i)=>tr([v,...groups.map(g=>g.period[i])])),
      tr(['Total',...groups.map(g=>g.n)]));
    el('padNotes').textContent='The analyses shared '+p.common.toLocaleString('en-US')+' hours. Pad 2 recovered '+p.recovered_constant_pad1+' of the 810 hours excluded for constant readings. After refitting and recalibrating, '+g.changed+' of '+g.n+' full-record checks changed from incompatible to compatible. Among '+e.n+' wide-envelope contrasts, '+e.nominal_flips+' nominal signs changed and '+e.changed+' audit labels changed. Both the sample and the input changed.';
  });
  showSummary('sampling_exact_summary','samplingNotes',['sampleSystem','sampleBudget'],(data,el)=>{
    const a=data[el('sampleSystem').value][parseInt(el('sampleBudget').value,10)];
    const pct=x=>(100*x).toFixed(2)+'%';
    metrics('sampleCards',[
      ['Uniform hit rate',pct(a.uniform)],['Adaptive hit rate',pct(a.adaptive)],
      ['Adaptive minus uniform',(a.gain>0?'+':'')+(100*a.gain).toFixed(2)+' pp'],['Checks',a.cases]
    ]);
    el('samplingNotes').textContent='The adaptive hit rate was higher on '+a.positive+' checks and lower on '+a.negative+'. The difference in mean hit rates is measured in percentage points (pp).';
  });
}


// Post hoc full-record counts at the study's two calibration envelopes, ξ = 0.
// Each row gives protected, reversible, incompatible and, for the subset with
// finite positive inner width, reversible and incompatible counts.
export const calibrationCounts={
  pooled:[[96,14,1160,2,55],[572,73,625,34,23]],
  operating:[[89,13,1078,2,50],[531,68,581,31,21]],
  reference:[[7,1,82,0,5],[41,5,44,3,2]]
};
if(typeof document!=='undefined'){
  const group=document.getElementById('followGroup');
  function observed(){
    const rows=calibrationCounts[group.value];
    const labels=['95th percentile','Maximum'];
    document.getElementById('followRows').replaceChildren(...rows.map((v,i)=>tr([labels[i],...v.slice(0,3).map(n=>n.toLocaleString('en-US'))])));
    const [[,,,r0,i0],[,,,r1,i1]]=rows;
    document.getElementById('finiteNotes').textContent='Of the '+(r0+i0)+' contrasts with a positive finite first-pass inner window in this group, '+r0+' were reversible and '+i0+' incompatible at the 95th percentile. At the maximum, '+r1+' were reversible and '+i1+' incompatible. Neither tolerance fell inside those finite windows.'+(group.value==='reference'?'':' The two additional intervals below binary64 resolution were reversible at both calibrations.');
  }
  group.addEventListener('change',observed);observed();
}
