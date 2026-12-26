import assert from 'node:assert/strict';import {readFileSync} from 'node:fs';import {view,labels} from './conformal.js';
const d=JSON.parse(readFileSync(new URL('./conformal.json',import.meta.url)));
assert.equal(d.fit_count,105);assert.equal(d.record_bonferroni_90_finite,0);
for(const task of Object.keys(labels))for(const level of d.levels){const v=view(d,task,level);assert.equal(v.fits,15);assert.equal(Object.values(v.cross).reduce((a,b)=>a+b,0),v.supported);assert.equal(v.both,v.same);assert(v.pair_correct<=v.pair_decisive);assert(v.marginalPct>=0&&v.marginalPct<=100);assert(v.pairPct>=0&&v.pairPct<=100);assert.equal(v.pfi.length,task==='battery'?5:3)}
assert.equal(view(d,'hydraulic',90).cp_calls,2);assert.equal(view(d,'hydraulic',90).mcsa_calls,23);assert.equal(view(d,'whut',90).same,5);assert.equal(view(d,'nist',90).gates.incompatible,15);console.log('21 response-level controls and aggregate reconciliations passed')
