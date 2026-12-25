import assert from 'node:assert/strict';
import fs from 'node:fs';
const e=JSON.parse(fs.readFileSync(new URL('c07_extension.json',import.meta.url)));
assert.equal(e.computed,30); assert.equal(e.resolved,30);assert.equal(e.features.length,6);assert.equal(e.robot.length,2);
for(const r of e.primary_exchange){
  assert(r.lower<=r.upper);
  assert(r.status==='EMPTY'?r.margin_upper<0:r.margin_lower>=0);
  assert(r.trace.length>0); assert(r.proof_rows>=1);
}
const r=e.robot.find(x=>x.name==='RH0');const g=r.gates.find(x=>Number(x.eps)===.05);
assert.match(g.grid,/NONEMPTY|FEASIBLE/);assert.equal(g.full,'EMPTY');assert.match(g.recal,/NONEMPTY|FEASIBLE/);
assert.equal(e.robot.find(x=>x.name==='R0').gates.filter(g=>g.full==='EMPTY').length,0);
console.log('PASS C07 extension aggregates and raw robot gate');
