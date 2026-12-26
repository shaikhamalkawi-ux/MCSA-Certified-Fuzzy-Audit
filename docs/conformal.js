export const labels={battery:"Battery capacity",hydraulic:"Hydraulic electrical power",solar:"PVDAQ inverter power",nist:"NIST CT power",nist_alt:"NIST shunt-labelled power",nist_bcpm:"NIST breaker-panel power",whut:"WHUT pipeline pressure"};
export function view(data,task,level){const q=data.domains[task]?.[String(level)];if(!q)throw Error("Unknown comparison");const pct=(a,b)=>b?100*a/b:0;return {...q,marginalPct:pct(q.marginal_covered,q.audit_n),pairPct:pct(q.pair_covered,q.pairs_n),compatible:q.gates.compatible||0,pfi:[...data.pfi90[task]].sort((a,b)=>b.mean_score_change-a.mean_score_change)}}
function render(data){
 const $=id=>document.getElementById(id),add=(parent,tag,txt)=>{const e=document.createElement(tag);e.textContent=txt;parent.append(e);return e},fmt=v=>v.toLocaleString('en-US'),pct=v=>v.toFixed(1)+'%';
 const t=$('task');for(const [key,label] of Object.entries(labels)){let opt=add(t,'option',label);opt.value=key}t.value='hydraulic';
 function update(){const v=view(data,t.value,$('level').value);$('marginal').textContent=pct(v.marginalPct);$('marginalCount').textContent=fmt(v.marginal_covered)+' / '+fmt(v.audit_n)+' row occurrences';$('pair').textContent=pct(v.pairPct);$('pairCount').textContent=fmt(v.pair_covered)+' / '+fmt(v.pairs_n)+' pair occurrences';$('gate').textContent=v.compatible+' / '+v.fits;$('gateNote').textContent=(v.gates.incompatible||0)+' incompatible, '+(v.gates.unresolved||0)+' unresolved';
 $('bars').replaceChildren();for(const [label,value,cls] of [['Individual',v.marginalPct,''],['Measured pairs',v.pairPct,'pair']]){let r=add($('bars'),'div','');r.className='barrow';add(r,'span',label);let track=add(r,'div','');track.className='track';let bar=add(track,'div','');bar.className='fill '+cls;bar.style.width=value+'%';add(r,'span',pct(value))}
 $('pairDecisions').textContent='Strict measured-pair calls: '+fmt(v.pair_decisive)+'; correct directions among calls: '+fmt(v.pair_correct)+'.';
 $('support').textContent=fmt(v.supported)+' supported operating contrast occurrences; same frozen anchors and steps.';
 $('cp').textContent=fmt(v.cp_calls);$('mcsa').textContent=fmt(v.mcsa_calls);$('both').textContent=fmt(v.same);
 $('cross').replaceChildren();for(const [key,count] of Object.entries(v.cross)){let tr=add($('cross'),'tr','');let [a,b]=key.split('|');add(tr,'td',a);add(tr,'td',b.replaceAll('_',' '));add(tr,'td',fmt(count))}
 $('pfi').replaceChildren();for(const f of v.pfi){let tr=add($('pfi'),'tr','');add(tr,'td',f.feature);add(tr,'td',f.mean_score_change.toFixed(5));add(tr,'td',String(f.fits))}
 $('bonf').textContent=data.record_bonferroni_90_finite+' of '+data.fit_count+' fits have sufficient calibration rows for a finite simple 90% whole-record Bonferroni band. This does not rule out other simultaneous prediction methods.'}
 t.addEventListener('change',update);$('level').addEventListener('change',update);update();
}
if(typeof document!=='undefined'){fetch('conformal.json').then(r=>{if(!r.ok)throw Error('Data unavailable');return r.json()}).then(render).catch(e=>document.getElementById('error').textContent=e.message)}
