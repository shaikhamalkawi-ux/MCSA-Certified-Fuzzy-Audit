export const LABELS={nist:'NIST · CT meter',nist_alt:'NIST · shunt-labelled',nist_bcpm:'NIST · breaker panel',whut:'WHUT · later pressure'};
const FEATURES={insolation_kWh:'Array insolation',ambient_degC:'Ambient temperature',module_degC:'Backside temperature',pre1_mean:'Earlier pressure 1',flow1_mean:'Earlier flow 1',flow2_mean:'Earlier flow 2'};
const RADIUS={zero:'Zero',sd_0p01:'0.01 output SD',CT_minus_shunt_q95_abs_W:'CT/shunt cal. 95th percentile',CT_minus_shunt_max_abs_W:'CT/shunt cal. maximum',CT_minus_BCPM_q95_abs_W:'CT/BCPM cal. 95th percentile',CT_minus_BCPM_max_abs_W:'CT/BCPM cal. maximum',CT_instrument_220p4W:'CT instrument scenario · 220.4 W',BCPM_500W:'BCPM range scenario · 500 W',BCPM_100W_conditional:'Conditional high-power · 100 W',BCPM_minus_shunt_q95_abs_W:'BCPM/shunt cal. 95th percentile',BCPM_minus_shunt_max_abs_W:'BCPM/shunt cal. maximum'};
export function getCase(data,site,fold,family){const matches=data.cases.filter(c=>c.domain===site&&c.fold===Number(fold)&&c.family===family);if(matches.length!==1)throw Error('No unique case');return matches[0]}
export function direction(q,radius){if(!q.supported)return{label:'Outside empirical support',interval:'Unavailable',protected:false};const z=q.radii[radius];if(!z)throw Error('Unknown scenario');if(!z.survives)return{label:'No certified positive inner interval',interval:'—',protected:false};return{label:(q.sign===1?'Positive':'Negative')+(q.tag==='inherited'?' · inherited direction':' · finite interval'),interval:'['+fmt(q.feas_upper+z.xi)+', '+(q.right_inner===null?'∞':fmt(q.right_inner-z.xi))+') SD',protected:z.protect_max}}
function fmt(x){return Number(x).toLocaleString('en-US',{maximumSignificantDigits:7})}
function select(el,values,labels){const prev=el.value;el.replaceChildren(...values.map(v=>new Option(labels[v]??v,v)));if(values.includes(prev))el.value=prev}
function tr(d){const r=document.createElement('tr');for(const v of d){const c=document.createElement('td');c.textContent=v;r.append(c)}return r}
async function mount(){
 const $=id=>document.getElementById(id), txt=(id,t)=>{$(id).textContent=t};
 try{const res=await fetch('validation.json');if(!res.ok)throw Error('Data unavailable');const d=await res.json();txt('fitTotal',d.cases.length);
 function viewPair(){const p=d.pairs[$('pairFold').value][$('pair').value];txt('dq95',fmt(p.calibration.q95_abs_W)+' W');txt('dmax',fmt(p.calibration.max_abs_W)+' W');txt('calRows',p.calibration.n+' calibration hours');txt('exceeds',p.audit.exceeds_max_abs_W+' / '+p.audit.n);txt('auditRows',p.audit.exceeds_q95_abs_W+' above 95th percentile');$('pairTable').replaceChildren(...Object.entries(p).map(([k,v])=>tr([k,...['signed_mean_W','median_abs_W','q95_abs_W','max_abs_W'].map(m=>fmt(v[m])+' W')])));}
 function update(reset){const c=getCase(d,$('site').value,$('split15').value,$('model15').value);if(reset){const labels={};c.windows.forEach((q,i)=>labels[String(i)]=q.kind+' · '+FEATURES[q.feature]+' · '+q.h+(q.supported?'':' (unsupported)'));select($('query15'),c.windows.map((_,i)=>String(i)),labels);select($('radius15'),['zero','sd_0p01',...Object.keys(c.scenarios_W)],RADIUS);}const q=c.windows[Number($('query15').value)],name=$('radius15').value,v=direction(q,name);
 txt('case15',LABELS[c.domain]+' · '+c.audit_rows+' full audit rows · NRMSE '+fmt(c.nrmse)+' · '+q.neighbours.join(' / ')+' eligible neighbours');
 txt('verdict15',v.label);txt('interval15',v.interval);txt('budget15',q.supported?'ξ = '+fmt(q.radii[name].xi)+' output SD'+(name in c.scenarios_W?' ('+fmt(c.scenarios_W[name])+' W)':''):'Coverage screen failed.');txt('qnote',v.protected?'The maximum calibration tolerance lies inside the verified interval.':'A strict direction is not certified at the maximum calibration tolerance under this scenario.');$('qnote').classList.toggle('valid',v.protected);txt('gates15','95th percentile: '+c.gates[0]+' · Maximum: '+c.gates[1]);}
 for(const k of ['pair','pairFold'])$(k).addEventListener('change',viewPair);
 for(const k of ['site','split15','model15'])$(k).addEventListener('change',()=>update(true));
 for(const k of ['query15','radius15'])$(k).addEventListener('change',()=>update(false));
 viewPair();update(true);
 const l=d.source_log;txt('log15',l.zeros_on_logged_dates+' of '+l.zero_CT_shunt_BCPM_positive+' shared-zero hours fall on documented event dates; '+l.excluded+' eligible hours removed in the sensitivity only.');
 $('logDates15').replaceChildren(...Object.entries(l.dates).map(([date,v])=>tr([date,v.event,v.eligible_hours,v.paired_zero])));
 $('screen15').replaceChildren(...Object.entries(d.log_screen).map(([k,v])=>tr([LABELS[k],d.domains[k].gates['1_NONEMPTY']||0,v.gates['1_NONEMPTY']||0,Object.entries(v.gate_changes).filter(([t,n])=>t.split('_')[1].split('->')[0]!==t.split('->')[1]).reduce((acc,[t,n])=>acc+n,0)])));
 $('counts15').replaceChildren(...Object.entries(d.domains).map(([k,v])=>{const w=v.window_counts.operating,n=Object.values(w).reduce((a,b)=>a+b,0),u=w.unsupported||0;return tr([LABELS[k],v.fits,(n-u)+' / '+n,w.inherited||0,w.finite_inner||0,(w.zero_proved||0)+(w.no_inner_unresolved||0),(v.gates['1_NONEMPTY']||0)+' / 15'])}));
 }catch(e){$('err15').hidden=false;txt('err15',e.message)}
}
export const SCENARIO_LABELS={base:'Baseline',lambda_low:'Low ridge',lambda_high:'High ridge',eta_low:'Tight objective',eta_high:'Wide objective',epsilon_low:'Tight prediction',epsilon_high:'Wide prediction',bias_minus:'Common shift −',bias_plus:'Common shift +'};
export function budgetCounts(data,key){
 const v=data.scenarios[key];if(!v)throw Error('Unknown scenario');
 const c=v.counts,p=v.parameters;
 return {label:SCENARIO_LABELS[key],parameters:p,counts:[c.inherited||0,c.finite||0,c.no_positive_inner||0],changed:c.label_changed||0,protected:c.protected_at_original_max||0};
}
async function mountBudget(){
 const $=id=>document.getElementById(id), txt=(id,t)=>{$(id).textContent=t};
 try{
  const res=await fetch('budget_sensitivity.json');if(!res.ok)throw Error('Sensitivity data unavailable');const d=await res.json();
  const keys=Object.keys(d.scenarios);select($('scenario16'),keys,SCENARIO_LABELS);
  $('budgetTable16').replaceChildren(...keys.map(k=>{const v=budgetCounts(d,k),p=v.parameters;return tr([v.label,p.lambda,p.eta,p.epsilon,p.bias_SD,...v.counts,v.changed,v.protected])}));
  function update(){const v=budgetCounts(d,$('scenario16').value);txt('budgetCounts16',v.counts.join(' / '));txt('budgetChanges16',v.changed+' / 45');txt('budgetProtected16',v.protected+' / 45')}
  $('scenario16').addEventListener('change',update);update();
 }catch(e){$('err16').hidden=false;txt('err16',e.message)}
}
if(typeof document!=='undefined'){mount();mountBudget();}
