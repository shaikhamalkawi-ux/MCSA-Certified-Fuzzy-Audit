import {fraction,approx,evaluateCard,parseCSV,parseXlsx,screenRows} from './practical-core.js';
const $=id=>document.getElementById(id),set=(id,text)=>{$(id).textContent=text};
const fmt=(v,n=3)=>Number.isFinite(v)?Number(v.toFixed(n)).toLocaleString('en-US',{maximumFractionDigits:n}):'—';
const descriptions={INCOMPATIBLE:'Withhold — record incompatible',COMPATIBLE:'Record compatible',POSITIVE:'Report a conditional positive direction',NEGATIVE:'Report a conditional negative direction',NO_UNIQUE_STRICT_SIGN:'Withhold — no unique strict sign',WITHHELD:'Withhold — record incompatible',UNRESOLVED:'Withhold — not certified',NEEDS_SOLVER:'Further optimization required',ALL_COMPATIBLE:'All permitted response records compatible',ALL_INCOMPATIBLE:'All permitted response records incompatible',NOT_CERTIFIED:'Uniform compatibility not certified'};
function populate(el,values){el.replaceChildren(...values.map(([value,label])=>Object.assign(document.createElement('option'),{value,textContent:label})))}
let examples=[];
function render(){
 const e=examples[Number($('example').value)],s=e.scenarios[Number($('scenario').value)];if(!e||!s)return;
 const d=evaluateCard(e.bounds,s.tau,s.xi);
 const phys=x=>fmt(approx(fraction(x))*e.outputSD,3)+' '+e.responseUnit;
 set('context',e.feature);set('step','Step: '+fmt(e.stepPhysical,5)+' '+({hydraulic:'bar',pv:'W/m²',nist:'°C'}[e.id])+' ('+e.stepSD+' input SD).');set('coverage',fmt(e.fitRows,0)+' fit rows; '+fmt(e.auditRows,0)+' complete audit rows.');
 set('tau',phys(s.tau));set('xi',phys(s.xi));set('threshold',phys(e.bounds.feasibility.upper));set('loss',e.bounds.loss['1'].kind==='infinite'?'Inherited; no finite upper endpoint':e.bounds.loss['1'].kind==='finite'?phys(e.bounds.loss['1'].lower):'Unresolved');
 set('nominal',descriptions[d.sign]);set('robust','With the selected response error: '+(d.robust_sign==='POSITIVE'||d.robust_sign==='NEGATIVE'?descriptions[d.robust_sign]:d.robust_gate==='ALL_INCOMPATIBLE'?descriptions[d.robust_gate]:'Withhold — uniform sign not certified')+'.');
 $('exampleDecision').className='status '+(['POSITIVE','NEGATIVE'].includes(d.robust_sign)?'ok':'warn');set('interpretation',e.notes);
}
function switchExample(){const e=examples[Number($('example').value)];populate($('scenario'),e.scenarios.map((s,i)=>[i,s.label]));render()}
$('example').addEventListener('change',switchExample);$('scenario').addEventListener('change',render);
fetch('practical_examples.json').then(r=>{if(!r.ok)throw Error('Archived examples unavailable.');return r.json()}).then(d=>{examples=d;populate($('example'),d.map((e,i)=>[i,e.title]));switchExample()}).catch(e=>set('examplesError',e.message));

let imported=null;
function clearResult(){for(const id of ['count','residual','worst','conflicts'])set(id,'—');set('gate','No result yet');set('gateDetail','Set the limits independently of the desired direction.');set('robustGate','');$('screenDecision').className='status';$('screenPreview').replaceChildren();set('screenError','')}
$('data').addEventListener('input',()=>{imported=null;$('file').value='';set('fileStatus','Using pasted CSV.');clearResult()});
for(const id of ['tolerance','budget','radius'])$(id).addEventListener('input',clearResult);
$('file').addEventListener('change',async()=>{
 imported=null;clearResult();$('data').value='';const f=$('file').files[0];if(!f)return;
 try{if(f.size>10*1024*1024)throw Error('Limit: 10 MB.');const ext=f.name.split('.').pop().toLowerCase();if(ext==='csv'){const t=await f.text();imported=parseCSV(t);$('data').value=t.length<30000?t:''}else if(ext==='xlsx'){imported=await parseXlsx(await f.arrayBuffer())}else throw Error('Select a CSV or XLSX file.');
 set('fileStatus','Loaded '+f.name+' ('+Math.max(0,imported.length-1)+' data rows); click Check all rows.');
 }catch(e){imported=null;set('fileStatus','File not loaded.');set('screenError',e.message)}
});
$('loadDemo').addEventListener('click',()=>{imported=null;$('file').value='';$('data').value='id,measured,predicted\nsynthetic_1,100,101\nsynthetic_2,110,100\nsynthetic_3,105,104';$('tolerance').value='5';$('budget').value='2';$('radius').value='0';set('fileStatus','Synthetic teaching example (not research measurements).');clearResult()});
function preview(rows){const table=document.createElement('table'),head=document.createElement('thead'),tbody=document.createElement('tbody');for(const [i,row] of rows.slice(0,6).entries()){const tr=document.createElement('tr');for(const v of row){const td=document.createElement(i?'td':'th');td.textContent=String(v);tr.append(td)}(i?tbody:head).append(tr)}table.append(head,tbody);$('screenPreview').replaceChildren(table)}
$('check').addEventListener('click',()=>{
 clearResult();
 try{const rows=imported??parseCSV($('data').value),a=screenRows(rows,$('tolerance').value,$('budget').value,$('radius').value);
 set('count',fmt(a.rows,0));set('residual',fmt(approx(fraction(a.R)),8));set('worst',a.worst);set('conflicts',fmt(a.mandatory,0));set('gate',descriptions[a.nominal]);set('gateDetail','Feasibility threshold is bounded by '+fmt(approx(fraction(a.lower)),8)+' to '+fmt(approx(fraction(a.upper)),8)+' (input units).');set('robustGate',descriptions[a.robust]+'.');$('screenDecision').className='status '+(a.nominal==='COMPATIBLE'?'ok':'warn');preview(rows)
 }catch(e){set('screenError',e.message)}
});
