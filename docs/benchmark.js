import {decimal} from './math.js';
const strict=v=>v==='POSITIVE'||v==='NEGATIVE';
export function classify(bounds,tau,xi){
 const t=decimal(tau),x=decimal(xi),z=decimal(0);
 if(t.cmp(z)<0||x.cmp(z)<0)throw Error('Budgets must be nonnegative');
 const l=decimal(bounds.feasibility.lower),u=decimal(bounds.feasibility.upper),loss=bounds.loss;
 if(l.cmp(z)<0||l.cmp(u)>0)throw Error('Invalid feasibility interval');
 for(const s of ['1','-1']){const a=loss[s];if(!['infinite','finite','open'].includes(a.kind))throw Error('Unknown loss status');if(a.kind==='finite'&&(decimal(a.lower).cmp(l)<0||decimal(a.lower).cmp(decimal(a.upper))>0))throw Error('Invalid loss interval')}
 const protectedAt=(s,r)=>loss[s].kind==='infinite'||(loss[s].kind==='finite'&&t.add(r).cmp(decimal(loss[s].lower))<0);
 const sign=r=>{const p=protectedAt('1',r),n=protectedAt('-1',r);if(p&&n)throw Error('Conflicting signs');return p?'POSITIVE':n?'NEGATIVE':'UNRESOLVED'};
 const gate=t.cmp(u)>=0?'COMPATIBLE':t.cmp(l)<0?'INCOMPATIBLE':'UNRESOLVED';
 let s=gate==='COMPATIBLE'?sign(z):gate==='INCOMPATIBLE'?'WITHHELD':'UNRESOLVED';
 if(gate==='COMPATIBLE'&&s==='UNRESOLVED'&&['1','-1'].every(k=>loss[k].kind==='finite'&&t.cmp(decimal(loss[k].upper))>=0))s='NO_UNIQUE_STRICT_SIGN';
 const rgate=t.cmp(u.add(x))>=0?'ALL_COMPATIBLE':t.cmp(l.sub(x))<0?'ALL_INCOMPATIBLE':'NOT_CERTIFIED';
 const rs=rgate==='ALL_COMPATIBLE'?sign(x):rgate==='ALL_INCOMPATIBLE'?'WITHHELD':'UNRESOLVED';
 return {gate,sign:s,robust_gate:rgate,robust_sign:rs}
}
export function caseReport(c,j,tau,xi){
 const q=c.queries[j],d=classify(q.bounds,tau,xi);
 return {schema:'mcsa-bench-view/1',case:c.id,geometry:c.geometry,error:c.error,reference:c.reference,latent:c.latent,query:j+1,tau,xi,bounds:q.bounds,oracle_f:q.oracle_f,oracle_loss:q.oracle_loss,decisions:d,notice:'Benchmark report only. Synthetic latent direction is not a general causal label. Full proof replay is in Python.'};
}
export function importedCard(obj){
 const c=obj?.card??obj;
 if(!['mcsa-audit-card/1.0','mcsa-audit-card/1.1'].includes(c?.schema)||typeof c.model_sha256!=='string'||!c.bounds||!c.features||!c.decisions)throw Error('Choose an MCSA Python audit bundle or card (1.0 or 1.1).');
 const decisions=classify(c.bounds,c.tau,c.xi);
 if(Object.keys(decisions).some(k=>decisions[k]!==c.decisions[k]))throw Error('Card decisions do not match its own bounds.');
 return {card:c,decisions,notice:'Local preview only: model hashes and proof witnesses have NOT been verified in this browser. Use the Python verify command.'}
}
const label=s=>String(s).replaceAll('_',' ').toLowerCase().replace(/^./,a=>a.toUpperCase());
const num=v=>decimal(v).num().toPrecision(5);
function download(obj,name){const url=URL.createObjectURL(new Blob([JSON.stringify(obj,null,2)+'\n'],{type:'application/json'}));const a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)}
function render(data){
 const $=s=>document.getElementById(s), s=data.summary;
 $('validated').textContent=s.query_certificates; $('checks').textContent=s.radius_evaluations.toLocaleString(); $('errors').textContent=s.false_conclusive_assertions;
 const option=(dst,value,text)=>{const n=document.createElement('option');n.value=value;n.textContent=text;dst.append(n)};
 const all=$('case');for(const c of data.cases) option(all,c.id,c.geometry+' · fitted x1 '+c.reference[0]+' · latent x1 '+c.latent[0]+' · '+label(c.error));
 all.value=data.cases.find(c=>c.geometry==='coupled'&&c.reference[0]===.5&&c.latent[0]===1&&c.error==='alternating').id;
 for(const t of data.tau)option($('tau'),t,t);for(const x of data.xi)option($('xi'),x,x);$('tau').value='1/2';$('xi').value='1/4';
 let current;
 function boundsText(b){return '['+num(b.lower)+', '+num(b.upper)+']'}
 function update(){
  const c=data.cases.find(c=>c.id===all.value),j=Number($('coordinate').value);current=caseReport(c,j,$('tau').value,$('xi').value);
  const d=current.decisions,q=c.queries[j];$('ref').textContent=c.reference[j];$('truth').textContent=c.latent[j];$('gate').textContent=label(d.gate);$('direction').textContent=label(d.sign);$('robustGate').textContent=label(d.robust_gate);$('robustDir').textContent=label(d.robust_sign);
  $('baseline').textContent=boundsText(q.bounds.feasibility);$('oracle').textContent=q.oracle_f;
  for(const [id,k,idx] of [['plus','1',0],['minus','-1',1]]){const v=q.bounds.loss[k];$(id).textContent=v.kind==='finite'?boundsText(v):label(v.kind);$(id+'Oracle').textContent=q.oracle_loss[idx]??'Infinity'}
  const latent=c.latent[j]===0?'Zero':c.latent[j]>0?'Positive':'Negative';$('comparison').textContent='Latent synthetic direction: '+latent+'. A protected model direction can disagree when the latent model lies outside the specified feasible class.';
 }
 for(const id of ['case','coordinate','tau','xi'])$(id).addEventListener('change',update);update();$('download').addEventListener('click',()=>download(current,'mcsa-bench-report.json'));
 const tb=$('groups');for(const [key,g] of Object.entries(data.groups)){const row=document.createElement('tr');for(const value of [key.replace('|',' · ').replaceAll('_',' '),g.nominal_protected+' / '+g.nominal,g.robust_protected+' / '+g.radius]){const td=document.createElement('td');td.textContent=value;row.append(td)}tb.append(row)}
 $('included').textContent=s.nominal_protected_included;$('excluded').textContent=s.nominal_protected_excluded;$('disagree').textContent=s.nominal_latent_disagree_excluded;
 $('import').addEventListener('change',async()=>{const f=$('import').files[0];if(!f)return;try{if(f.size>20_000_000)throw Error('Use Python for files above 20 MB.');const v=importedCard(JSON.parse(await f.text()));$('localError').textContent=v.notice;$('localCard').textContent=JSON.stringify(v.card,null,2)}catch(e){$('localError').textContent=e.message;$('localCard').textContent=''}});
}
if(typeof document!=='undefined'){
 fetch('benchmark.json').then(r=>{if(!r.ok)throw Error('Benchmark unavailable');return r.json()}).then(render).catch(e=>document.getElementById('error').textContent=e.message);
 fetch('benchmark_engineering.json').then(r=>{if(!r.ok)throw Error('Engineering aggregate unavailable');return r.json()}).then(d=>{document.getElementById('realFits').textContent=d.fits_inspected;document.getElementById('realCards').textContent=d.cards;document.getElementById('realMatch').textContent=d.identical_c18_decisions+' / '+d.cards}).catch(e=>document.getElementById('error').textContent=e.message);
}
