import fs from 'node:fs';
import assert from 'node:assert/strict';
import {hitProbability} from './sampling.js';
const a=JSON.parse(fs.readFileSync(new URL('c07_summary.json',import.meta.url)));
assert.equal(a.version,'C07');assert.equal(a.rows.length,66);
let count=0;
for(let x of a.rows){
 const p=hitProbability(x.lengths,x.excluded,128);
 assert(Math.abs(1-p-x.srs_hi)<1e-12);
 if(x.sample95){count++;assert(hitProbability(x.lengths,x.excluded,x.sample95)>=.95-1e-14);assert(hitProbability(x.lengths,x.excluded,x.sample95-1)<.95)}
}
assert.equal(count,36);assert.throws(()=>hitProbability([10],[11],2));assert.throws(()=>hitProbability([4],[1],5));
assert.equal(hitProbability([4],[1],4),1);assert.equal(hitProbability([4],[0],4),0);
console.log('PASS 66 finite-population controls and 36 sample-size boundaries, edges and input rejection.');
