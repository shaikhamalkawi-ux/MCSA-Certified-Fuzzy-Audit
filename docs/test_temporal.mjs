import assert from 'node:assert/strict';
import fs from 'node:fs';
import {view} from './temporal.js';
const data=JSON.parse(fs.readFileSync(new URL('c08_summary.json',import.meta.url)));
assert.equal(data.status.audits,15);
assert.equal(data.status.decisions,135);
assert(!data.audits.some(a=>a.audit.includes('pilot')));
for(const a of data.audits) for(const g of a.gates) {
  assert(!(g.grid==='EMPTY' && g.full==='NONEMPTY'));
  assert(!(g.full==='NONEMPTY' && g.recal==='EMPTY'));
  for (const b of [32,64,128,256,512,1024]) {
    const x=view(data,a.audit,g.eps,b);
    for(const d of x.designs) assert(d.hit_lower>=0 && d.hit_lower<=d.hit_upper && d.hit_upper<=1);
  }
}
const x=view(data,'F16_SineSw','0.05',128);
assert(x.designs.find(z=>z.design==='srs').hit_lower>.86);
assert(x.designs.find(z=>z.design==='window').hit_upper<.13);
console.log('PASS C08 all audited cases, design controls, range and nested gates');
