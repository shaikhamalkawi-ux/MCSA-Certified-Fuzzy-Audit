import assert from 'node:assert/strict';
import fs from 'node:fs';
import {coreProbability,selectCase,decide} from './engineering.js';
const d=JSON.parse(fs.readFileSync(new URL('./engineering_summary.json',import.meta.url)));
assert.equal(d.cases.length,45);
assert.ok(Math.abs(coreProbability(4,2,2)-1/6)<1e-15);
assert.equal(coreProbability(10,1,2),0);assert.equal(coreProbability(10,10,2),1);
assert.throws(()=>coreProbability(4,5,2));
let checked=0;
for(const x of d.cases){
 assert.equal(selectCase(d,x.domain,x.fold,x.family),x);
 assert.equal(x.effects.length,4);
 for(const e of x.effects.filter(y=>y.scope==='full')){
  const a=x.actions.find(y=>y.feature===e.feature);
  assert.equal(decide(x.states.full.gates[1],e.status),a.action);checked++;
 }
}
assert.equal(checked,90);
const x=selectCase(d,'battery',0,'affine');
assert.equal(x.states.grid.gates[1],'NONEMPTY');assert.equal(x.states.full.gates[1],'EMPTY');
console.log('45 case selectors; 90 data-bound decision checks; risk checks passed');
const aggregate=file=>{
  const read=prefix=>JSON.parse(fs.readFileSync(new URL(prefix+file+'.json',import.meta.url)));
  const app=read('./');
  assert.deepEqual(app,read('../study/aggregates/'));
  return app;
};
const pad=aggregate('pv_pad2');
const pop=pad.population;
for(const i of Object.keys(pop.all.period)){
  assert.equal(pop.primary.period[i]+pop.added.period[i]-pop.lost.period[i],pop.all.period[i]);
}
assert.equal(pop.primary.n-pop.lost.n,pop.common);
assert.equal(pop.common+pop.added.n,pop.all.n);
assert.equal(pad.gates.changed,pad.gates.transitions['EMPTY -> NONEMPTY']);
assert.equal(pad.effects.changed,0);
const totals=aggregate('cascade_summary').totals;
for(const eps of ['0.05','0.1','0.25']){
  const a=totals[eps];
  assert.equal(a.decisions,a.early_empty+a.early_nonempty+a.deferred);
  assert.ok(a.final_empty>=a.early_empty&&a.final_empty<=a.early_empty+a.deferred);
}
const exact=aggregate('sampling_exact_summary');
for(const domain of ['all','battery','hydraulic','solar']){
  for(const budget of [1,5,10,25,50]){
    const a=exact[domain][budget];
    assert.equal(a.positive+a.negative,a.cases);
    assert.ok(Math.abs(a.gain-(a.adaptive-a.uniform))<1e-14);
  }
}
console.log('Pad-2 sensitivity, three screen budgets, and 20 sampling summaries match the published aggregates.');
