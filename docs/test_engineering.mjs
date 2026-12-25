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
