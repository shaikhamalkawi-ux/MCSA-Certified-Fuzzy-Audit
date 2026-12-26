// All threshold comparisons use the binary64 values of the published outward bounds.
// Floating-point conversions below are restricted to display and plot coordinates.
const SCALE = 10n**36n;
function fixed(n) {
  const m=String(n).replace(/^\./,'0.').match(/^(\d+)(?:\.(\d*))?(?:[Ee]([+-]?\d+))?$/);
  if(!m)throw Error('Enter a nonnegative decimal value.');
  const power=36+Number(m[3]||0)-(m[2]||'').length;
  if(power<0||power>45)throw Error('Value exceeds calculator precision.');
  return BigInt(m[1]+(m[2]||''))*10n**BigInt(power);
}
// The export bounds are IEEE binary64 values. Preserve their exact direction
// when reducing to the 36-place decimal scale used for typed inputs.
function bound(n,roundUp) {
  if(!Number.isFinite(n)||n<0)throw Error('Missing or invalid threshold.');
  if(n===0)return 0n;
  const dv=new DataView(new ArrayBuffer(8));dv.setFloat64(0,n);
  const bits=dv.getBigUint64(0), ex=Number(bits>>52n);
  const sig=(bits&((1n<<52n)-1n))+(ex?(1n<<52n):0n);
  const power=(ex||1)-1075;
  const numerator=(sig*SCALE)<<BigInt(Math.max(0,power)),denominator=1n<<BigInt(Math.max(0,-power));
  return (numerator+(roundUp?denominator-1n:0n))/denominator;
}
const numberOf=x=>x===Infinity?Infinity:Number(x)/1e36;
const decimal=x=>String(x/SCALE)+'.'+String(x%SCALE).padStart(36,'0').replace(/0+$/,'').padEnd(1,'0');
const LOSS={positive:'lp',negative:'ln'};
export function windowAt(r,xi,tau){
  const error=fixed(xi), tolerance=fixed(tau);
  if(error>100n*SCALE||tolerance>100000n*SCALE)throw Error('Use ξ from 0 to 100 and τ from 0 to 100,000.');
  if(!r.supported)return {kind:'unsupported',inside:false};
  const lo=bound(r.uf,true)+error;
  let out=null;
  for(const [sign,key] of Object.entries(LOSS)){
    if(r[key]==null)continue;
    const hi=r[key]==='inf'?Infinity:bound(r[key],false)-error;
    if(hi<=lo)continue;
    if(out)throw Error('Contradictory direction bounds. Review the export.');
    const infinite=hi===Infinity;
    const midpoint=infinite?lo+SCALE/10n:(lo+hi)/2n;
    out={kind:infinite?'inherited':'finite',sign,lo:numberOf(lo),hi:numberOf(hi),
      lowerExact:decimal(lo),upperExact:infinite?'∞':decimal(hi),middle:decimal(midpoint),
      width:infinite?Infinity:numberOf(hi-lo),inside:tolerance>=lo&&tolerance<hi};
  }
  return out??{kind:r.lp==null||r.ln==null?'unresolved':'empty',inside:false};
}
export function aggregates(rows,xi){
  const counts={finite:0,inherited:0,unsupported:0,unresolved:0,empty:0};
  for(const r of rows)counts[windowAt(r,xi,0).kind]++;
  return counts;
}
const FEATURE={
  previous_capacity_Ah:'Previous capacity',elapsed_days:'Elapsed days',discharge_throughput_Ah:'Discharge throughput',
  pressure_bar:'Pressure',flow_l_min:'Flow',temp_degC:'Temperature',
  poa_W_m2:'Plane-of-array irradiance',ambient_degC:'Ambient temperature',module_degC:'Module temperature'
};
const RANK={battery:'previous capacity',hydraulic:'flow',solar:'irradiance'};
const MODEL={affine:'Affine ridge',quadratic:'Quadratic',hinge_spline:'Hinge spline',rbf:'Radial basis',tsk:'Takagi–Sugeno'};
const POINT={center:'Center · reference only',low:'Lower operating third',middle:'Middle operating third',high:'Upper operating third'};
const $=id=>document.getElementById(id);
function txt(id,value){$(id).textContent=value}
function fmt(v){
  if(v==null)return 'Unavailable';
  if(v==='inf'||v===Infinity)return '∞';
  const x=Number(v);
  return x>0&&x<1e-5?x.toExponential(4):String(+x.toFixed(7));
}
async function json(name){
  const response=await fetch(name);
  if(!response.ok)throw Error('Cannot load '+name);
  return response.json();
}
function options(id,values,labels={},fallback){
  const el=$(id),current=el.value;
  el.replaceChildren(...Array.from(new Set(values.map(String)),v=>new Option(labels[v]??v,v)));
  if([...el.options].some(o=>o.value===current))el.value=current;
  else if([...el.options].some(o=>o.value===fallback))el.value=fallback;
}
function plot(base,shift,tau){
  const p=$('plot');p.replaceChildren();
  const width=base.width;
  if(!width){
    p.setAttribute('aria-label','No supported inner interval available.');
    txt('leftTick','—');txt('rightTick','—');return;
  }
  let d=Number.isFinite(width)?width:Math.max(1,Math.max(tau,shift.lo??0)-base.lo);
  const left=Math.max(0,base.lo-d*.16),right=base.lo+d*1.16;
  const px=x=>100*(x-left)/(right-left);
  const add=(kind,a,b)=>{
    const item=document.createElement('span');item.className=kind;
    item.style.left=px(a)+'%';
    if(b!=null)item.style.width=(px(Math.min(b,right))-px(a))+'%';
    p.append(item);
  };
  add('base',base.lo,base.hi);
  if(shift.width)add('shield',shift.lo,shift.hi);
  if(tau>=left&&tau<=right)add('pin',tau);
  txt('leftTick',fmt(left));txt('rightTick',fmt(right)+(width===Infinity?' →':''));
  const off=tau<left||tau>right;
  p.setAttribute('aria-label','Initial width '+fmt(width)+', remaining width '+fmt(shift.width||0)+'. Tolerance '+fmt(tau)+(off?' outside chart range.':'.'));
  return off;
}
async function explorer(){
  const [all,cases]=await Promise.all([json('windows.json'),json('engineering_summary.json')]);
  let rows,current,model;
  const zero=()=>{$('xi').value='0'};
  const preset=v=>{$('tau').value=String(v);draw()};
  const ids=['domain','fold','family','feature','anchor','step'];
  function choose(){
    const [domain,fold,family]=ids.slice(0,3).map(id=>$(id).value);
    const match=r=>r.domain===domain&&Number(r.fold)===Number(fold)&&r.family===family;
    rows=all.filter(match);model=cases.cases.find(match);
    if(!model||!rows.length)throw Error('No matching window data.');
    [...$('fold').options].forEach(o=>{
      o.textContent=(domain==='battery'?'Group ':'Block ')+o.value+(domain!=='battery'&&o.value==='4'?' · forward':'');
    });
    options('feature',rows.map(r=>r.feature),FEATURE,'discharge_throughput_Ah');
    const feature=rows.filter(r=>r.feature===$('feature').value);
    options('anchor',Object.keys(POINT).filter(x=>feature.some(r=>r.anchor===x)),POINT,'center');
    const anchor=feature.filter(r=>r.anchor===$('anchor').value);
    options('step',anchor.map(r=>r.h),{},'0.25');
    current=anchor.find(r=>+r.h===+$('step').value);
    if(!current)throw Error('Unknown operating query.');
    txt('supportNote',current.anchor==='center'?'Reference only. This query uses the closest fitting row to the standardized mean, without the local coverage screen.':
      'Operating thirds ranked by '+RANK[domain]+'. '+(current.supported?'Both contrast endpoints pass the local coverage screen.':'Insufficient local coverage. This contrast is excluded.'));
    txt('presets','Calibration τ values are '+fmt(model.tau[0])+' and '+fmt(model.tau[1])+' SD.');
    const start=windowAt(current,0,0);
    $('tau').value=start.middle??model.tau[1];
    zero();draw();
  }
  function draw(){
    try{
      const xi=$('xi').value,tau=$('tau').value;
      const base=windowAt(current,0,tau),shift=windowAt(current,xi,tau);
      const kind=shift.kind;
      const off=plot(base,shift,+tau);
      $('middle').disabled=!shift.middle;
      $('windowError').hidden=true;
      $('windowBox').classList.remove('invalid');
      const head={unsupported:'Outside local coverage',unresolved:'Incomplete loss bounds',empty:'No inner interval at this error'};
      txt('direction',head[kind]??(shift.sign==='positive'?'Positive contrast':'Negative contrast'));
      txt('type',{finite:'Finite window',inherited:'Inherited protection',empty:'Withhold',unsupported:'Abstain',unresolved:'Abstain'}[kind]);
      txt('interval',shift.width?'['+fmt(shift.lo)+', '+fmt(shift.hi)+') SD':'—');
      $('interval').title=shift.width?'['+shift.lowerExact+', '+shift.upperExact+')':'';
      txt('precise',shift.width?'Conservative endpoints at calculator precision (SD) ['+shift.lowerExact+', '+shift.upperExact+').':'No certified interval to display at this error bound.');
      const message=shift.inside?'The chosen tolerance supports the indicated direction throughout the response-error bound.':
        kind==='unsupported'?'Withhold this interpretation because the contrast lacks neighboring training observations.':
        kind==='unresolved'?'No direction claim can be made with the available bounds.':
        kind==='empty'?'The inner bounds do not establish a robust direction. A reversal requires separate evidence.':
        'The chosen tolerance is outside the guaranteed interval. This alone cannot establish a reversal or incompatibility.';
      const tiny=current.domain==='solar'&&current.fold===1&&current.family==='hinge_spline'&&current.feature==='ambient_degC'&&current.anchor==='low'&&[0.1,0.25].includes(current.h);
      const detail=tiny?'Exact follow-up found a negative window narrower than 6.49 × 10⁻¹⁸ SD at zero error. No binary64 tolerance lies inside it. The calculator reports the original inner bounds.':kind==='empty'&&base.kind==='empty'?'Exact follow-up found opposite witnesses at minimum feasibility. No strict direction can be protected.':message;
      txt('verdict',detail+(off?' The τ marker is outside the plotted range.':''));
      $('verdict').classList.toggle('valid',shift.inside);
      for(const k of ['uf','lp','ln'])txt(k,current.supported?fmt(current[k]):'—');
      txt('width',tiny?'Below resolution':shift.width?fmt(shift.width):kind==='empty'?'0':'—');
      const ops=rows.filter(r=>r.anchor!=='center'),a=aggregates(ops,xi);
      txt('aggregate','Across '+ops.length+' operating queries for this fit at the chosen ξ, '+a.finite+' have a finite inner window, '+a.inherited+' inherit an unbounded window, '+a.empty+' have no certified width, '+a.unresolved+' are unresolved and '+a.unsupported+' lack support. Reference queries are excluded from these counts.');
    }catch(e){
      $('windowBox').classList.add('invalid');$('middle').disabled=true;txt('precise','');
      $('windowError').hidden=false;txt('windowError',e.message);
    }
  }
  for(const id of ids)$(id).addEventListener('change',choose);
  for(const id of ['xi','tau'])$(id).addEventListener('input',draw);
  for(const [key,v] of Object.entries({zero:0,small:0.005,moderate:0.01,large:0.05})){
    $(key).onclick=()=>{$('xi').value=String(v);draw()};
  }
  $('useP95').onclick=()=>preset(model.tau[0]);
  $('useMax').onclick=()=>preset(model.tau[1]);
  $('middle').onclick=()=>preset(windowAt(current,$('xi').value,0).middle);
  choose();$('windowBox').hidden=false;
}
async function pv(){
  const d=await json('pv_diagnostic.json'),q=d.qa,a=d.matched;
  const f=x=>x.toLocaleString('en-US');
  for(const [label,value] of [['Eligible inverter hours',f(q.primary.n)],['Paired hours',f(a.hours)],['Changed gate decisions',a.full_gates.changed+' / '+a.full_gates.n],['Changed effect labels',a.full_effects.changed+' / '+a.full_effects.n]]){
    const box=document.createElement('div'),name=document.createElement('dt'),count=document.createElement('dd');
    name.textContent=label;count.textContent=value;box.append(name,count);$('pvCards').append(box);
  }
  txt('pvQA','The eight submodules and the two inverters differed by '+q.submodule_check.mean_abs_diff_kW.toFixed(2)+' kW on average in absolute value. All '+q.meter_diagnostic.q4_pairs+' paired hours in Q4 2024 had positive inverter power and nonpositive signed meter power. The meter connection and sign convention remain uncertain.');
  txt('pvNotes','Across all paired full-record reference contrasts, '+a.full_effects.opposite_nominal+' of '+a.full_effects.n+' nominal signs differed. Both endpoints certified opposite signs in '+a.full_effects.opposite_certified+' cases, all on the same second-quarter block.');
  function show(){
    const rows=d.contrasts.filter(r=>r.fold===+$('pvFold').value&&r.feature===$('pvFeature').value);
    $('pvRows').replaceChildren(...rows.map(r=>{
      const item=document.createElement('tr');
      const opposite=[r.inverter,r.meter].sort().join()==='NEGATIVE,POSITIVE';
      if(opposite)item.className='opposite';
      for(const v of [MODEL[r.family],r.inverter,r.meter,opposite?'Opposite directions':r.inverter===r.meter?'Unchanged':'Changed']){
        const cell=document.createElement('td');cell.textContent=v;item.append(cell);
      }
      return item;
    }));
  }
  for(const id of ['pvFold','pvFeature'])$(id).addEventListener('change',show);
  show();
}
if(typeof document!=='undefined'){
  explorer().catch(e=>{$('windowError').hidden=false;txt('windowError',e.message)});
  pv().catch(e=>txt('pvNotes',e.message));
}
