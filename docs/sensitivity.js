const el=id=>document.getElementById(id);
const pretty={w1:'TSK · width 1',linear:'Global affine ridge','w0.5':'TSK · width 0.5',w2:'TSK · width 2'};
const label=s=>({EMPTY:'Incompatible',NONEMPTY:'Compatible',UNRESOLVED:'Unresolved'}[s]||'Not tested');
const pct=x=>(100*x).toFixed(3)+'%';
export function selection(data,name,eps,eta){
  const a=data.audits.find(x=>x.case===name);
  if(!a)throw Error('Unknown audit');
  return {a,rows:a.models.map(m=>({model:m.model,rmse:m.rmse,tau:m.tau,td:m.tau_full,g:m.gates.find(g=>g.eps===eps&&g.eta===eta)}))};
}
export function historical(data,name,eps){
  const a=data.hannover.find(x=>x.case===name),g=a?.gates.find(x=>x.eps===eps);
  if(!g)throw Error('Unknown historical case');
  return {a,g,designs:g.designs.filter(x=>x.b===128)};
}
function opts(node,arr){
  for(const a of arr){const o=document.createElement('option');o.value=a.case;o.textContent=a.case+' · '+a.rows.toLocaleString('en-US')+' rows';node.append(o)}
}
function row(body,vals){
  const r=document.createElement('tr');
  for(const v of vals){const c=document.createElement('td');c.textContent=v;r.append(c)}body.append(r);
}
async function load(){
  try{
    const response=await fetch('c09_summary.json');if(!response.ok)throw Error('Aggregate unavailable');const d=await response.json();
    el('c09Overview').textContent=d.source_cases+' matched audits · '+d.architecture_runs+' new model runs · '+d.verification.verified+' verified compatibility decisions. Not additional independent measurements.';
    const root=el('c09Case'),eps=el('c09Eps'),eta=el('c09Eta');
    opts(root,d.audits);root.value='ARTS_1Hz';
    const redraw=()=>{
      const x=selection(d,root.value,eps.value,eta.value);const body=el('c09Rows');body.replaceChildren();
      for(const r of x.rows)row(body,[pretty[r.model],r.rmse.toFixed(4),r.tau.toFixed(4),label(r.g?.sparse),label(r.g?.full),label(r.g?.calibrated)]);
      el('c09Scope').textContent=x.a.rows.toLocaleString('en-US')+' held-out rows · '+x.a.strata+' strata · '+x.rows.filter(r=>r.g).length+' of '+x.rows.length+' compared models tested at this budget.';
    };
    for(const node of [root,eps,eta])node.addEventListener('change',redraw);redraw();
    const h=el('h9Case'),e=el('h9Eps');opts(h,d.hannover);h.value=d.hannover[0].case;
    const render=()=>{
      const {a,g,designs}=historical(d,h.value,e.value);
      el('h9Status').textContent='Grid: '+label(g.sparse)+' · Full: '+label(g.full)+' · Wider envelope: '+label(g.calibrated)+' · '+g.mandatory.toLocaleString('en-US')+' individually excluded rows.';
      el('h9Fit').textContent='Full held-out prediction NRMSE: TSK '+a.rmse.toFixed(4)+' · linear ridge '+a.ridge.toFixed(4)+'.';
      const body=el('h9Rows');body.replaceChildren();const names={srs:'Random subset',phase_grid:'Circular grid phase',window:'Contiguous window'};
      for(const v of designs)row(body,[names[v.design],pct(v.hit_lower),pct(v.hit_upper)]);
    };
    for(const node of [h,e])node.addEventListener('change',render);render();
  }catch(e){el('c09Overview').textContent='Could not load C09: '+e.message}
}
if(typeof document!=='undefined')load();
