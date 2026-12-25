const el = id => document.getElementById(id);
const n = v => v.toLocaleString('en-US');
const pct = v => (100*v).toFixed(3)+'%';
const label = s => s === 'NONEMPTY' ? 'Compatible' : s === 'EMPTY' ? 'Incompatible' : 'Unresolved';
export function view(data, name, eps, budget) {
  const a=data.audits.find(x=>x.audit===name);
  if(!a) throw new Error('Unknown audit');
  const g=a.gates.find(x=>x.eps===eps);
  if(!g) throw new Error('Unknown epsilon');
  const designs=g.designs.filter(x=>x.b===Number(budget));
  if(designs.length!==3) throw new Error('Unavailable budget');
  return {a,g,designs};
}
async function load() {
  try {
    const r=await fetch('c08_summary.json');
    if(!r.ok) throw new Error('C08 summary unavailable');
    const data=await r.json(), root=el('c08Case'), eps=el('c08Eps'), budget=el('c08Budget');
    const s=data.status;
    el('c08Overview').textContent=n(s.audits)+' audit models · '+n(s.rows)+' held-out row appearances · '+s.lost+' grid-compatible / full-incompatible cases of '+s.budget_cases+' budget cases';
    for(const a of data.audits) {
      const o=document.createElement('option');o.value=a.audit;o.textContent=a.audit+' · '+n(a.rows)+' rows';root.append(o);
    }
    root.value='F16_SineSw';
    function render() {
      const x=view(data,root.value,eps.value,budget.value);
      el('c08Status').textContent='Fixed grid: '+label(x.g.grid)+' · Full: '+label(x.g.full)+' · Expanded training envelope: '+label(x.g.recal)+' · '+n(x.g.mandatory)+' mandatory rows';
      el('c08Scope').textContent='Budget '+n(Number(budget.value))+' per stratum × '+n(x.a.strata)+' strata. Conditional finite-record probabilities of detecting incompatibility.';
      const body=el('c08Rows');body.replaceChildren();
      const labels={srs:'Random subset without replacement',phase_grid:'Random circular grid phase',window:'Uniform contiguous window'};
      for(const d of x.designs) {
        const row=document.createElement('tr');
        for(const value of [labels[d.design],pct(d.hit_lower),pct(d.hit_upper)]) {
          const td=document.createElement('td');td.textContent=value;row.append(td);
        }body.append(row);
      }
      el('c08Fit').textContent='Normalized RMSE: TSK '+x.a.scores.tsk.toFixed(4)+' · linear ridge '+x.a.scores.linear.toFixed(4)+' · persistence / zero increment '+x.a.scores.persistence.toFixed(4)+'.';
    }
    for(const e of [root,eps,budget]) e.addEventListener('change',render);
    render();
  } catch(e) {el('c08Overview').textContent='Could not load the verified C08 data: '+e.message;}
}
if(typeof document!=='undefined') load();
