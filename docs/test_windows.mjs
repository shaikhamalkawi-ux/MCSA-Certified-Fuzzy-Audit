import fs from 'node:fs';
import assert from 'node:assert/strict';
import {windowAt,aggregates} from './windows.js';
import {calibrationCounts} from './engineering.js';
const load=n=>JSON.parse(fs.readFileSync(new URL(n,import.meta.url)));
const case1={supported:true,uf:1,lp:2,ln:1};
assert.equal(windowAt(case1,0,1).inside,true);
assert.equal(windowAt(case1,0,2).inside,false);
assert.equal(windowAt(case1,'.1','1.099999999999999999999').inside,false);
assert.equal(windowAt(case1,'.1','1.1').inside,true);
assert.equal(windowAt(case1,'.1','1.9').inside,false);
assert.equal(windowAt(case1,'.1','1.899999999999999999999').inside,true);
assert.equal(windowAt(case1,0.5,1.5).kind,'empty');
assert.equal(windowAt({...case1,lp:'inf'},10,11).kind,'inherited');
assert.equal(windowAt({...case1,lp:null},0,1).kind,'unresolved');
assert.equal(windowAt({...case1,supported:false},0,1).kind,'unsupported');
assert.equal(windowAt({...case1,uf:0.1,ln:0.1},0,'0.1').inside,false); // binary64 0.1 > decimal .1
for(const value of ['','-1',NaN,Infinity,101])assert.throws(()=>windowAt(case1,value,1));
assert.throws(()=>windowAt({...case1,ln:2},0,1));
const data=load('windows.json'),fits=load('engineering_summary.json').cases;
assert.equal(data.length,1305);
for(const fit of fits){
  const rows=data.filter(r=>r.domain===fit.domain&&r.fold===fit.fold&&r.family===fit.family);
  assert.equal(rows.length,29);assert.equal(rows.filter(r=>r.anchor==='center').length,2);
  assert.equal(new Set(rows.map(r=>[r.feature,r.anchor,r.h].join(':'))).size,29);
  for(const r of rows) {
    const w=windowAt(r,0,fit.tau[1]);
    const robust=windowAt(r,0.01,fit.tau[1]);
    if(robust.width)assert.ok(w.width>=robust.width);
    if(robust.inside)assert.ok(w.inside);
    if(!w.width)continue;
    assert.equal(windowAt(r,0,w.lowerExact).inside,true);
    assert.equal(windowAt(r,0,w.middle).inside,true);
    if(w.kind==='finite')assert.equal(windowAt(r,0,w.upperExact).inside,false);
    if(r.anchor==='center'&&w.inside){
      const e=fit.effects.find(t=>t.feature===r.feature&&t.scope==='full');
      assert.ok([w.sign.toUpperCase(),'UNRESOLVED'].includes(e.status));
    }
  }
}
const p=load('pv_diagnostic.json'),ps=p.matched.full_effects;
assert.equal(p.contrasts.length,ps.n);
assert.equal(p.contrasts.filter(r=>r.inverter!==r.meter).length,ps.changed);
assert.equal(p.contrasts.filter(r=>[r.inverter,r.meter].sort().join()==='NEGATIVE,POSITIVE').length,ps.opposite_certified);
assert.equal(p.qa.meter_diagnostic.pairs,p.matched.hours);
assert.equal(p.qa.primary.n,3984);
console.log('Window endpoints, error contraction, 1,305 queries and 30 paired PV effects passed.',aggregates(data,0));

// Cross-check calibration totals against the original case gates and window
// bounds. The extra strict reversal witnesses are checked in the Python replay.
for(const [group,counts] of Object.entries(calibrationCounts)){
  const keep=data.filter(r=>r.supported&&(group==='pooled'||(r.anchor==='center')===(group==='reference')));
  for(const [j,[protectedN,reversible,incompatible,finiteR,finiteI]] of counts.entries()){
    const classes=[0,0,0,0,0];
    for(const row of keep){
      const fit=fits.find(c=>c.domain===row.domain&&c.fold===row.fold&&c.family===row.family);
      const w=windowAt(row,0,fit.tau[j]);
      const empty=fit.states.full.gates[j]==='EMPTY';
      if(empty)classes[2]++;
      else if(w.inside)classes[0]++;
      else classes[1]++;
      if(w.inside)assert.equal(w.kind,'inherited');
      if(w.kind==='finite')classes[empty?4:3]++;
    }
    assert.deepEqual(classes,[protectedN,reversible,incompatible,finiteR,finiteI]);
  }
}
console.log('Empirical calibration totals agree with the full-record gates and window counts in all three groups.');
