import {readFileSync} from 'node:fs';
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {getCase,direction} from './validation.js';
const d=JSON.parse(readFileSync(new URL('./validation.json',import.meta.url)));
test('60 new verified cases and complete separate sensitivity',()=>{assert.equal(d.cases.length,60);assert.equal(d.source_log.zero_CT_shunt_BCPM_positive,22);assert.equal(d.source_log.zeros_on_logged_dates,22);assert.equal(d.source_log.retained,3130);assert.equal(Object.values(d.log_screen).reduce((a,b)=>a+b.fits,0),45)});
test('all 1,740 queries and unsupported frames',()=>{let n=0,u=0;for(const c of d.cases){assert.equal(c.windows.length,29);for(const q of c.windows){n++;if(!q.supported){u++;assert.equal(direction(q,'zero').protected,false);continue;}for(const [r,s] of Object.entries(q.radii)){assert.equal(direction(q,r).protected,s.protect_max);if(s.survives)assert.notEqual(direction(q,r).interval,'—')}}}assert.equal(n,1740);assert.equal(u,350)});
test('finite NIST windows lose protection under measured radii',()=>{let n=0;for(const c of d.cases.filter(x=>x.domain==='nist'))for(const q of c.windows.filter(x=>x.tag==='finite_inner')){n++;assert.ok(q.radii.zero.survives);assert.equal(q.radii.CT_minus_shunt_q95_abs_W.survives,false);assert.equal(q.radii.CT_instrument_220p4W.survives,false)}assert.equal(n,5)});
test('site, split and model select exactly',()=>{assert.equal(getCase(d,'whut',4,'tsk').domain,'whut');assert.throws(()=>getCase(d,'bad',4,'tsk'))});
