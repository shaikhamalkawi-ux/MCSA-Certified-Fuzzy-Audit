import assert from 'node:assert/strict';
import fs from 'node:fs';
const d=JSON.parse(fs.readFileSync(new URL('c09_summary.json',import.meta.url)));
assert.equal(d.audits.length,15);assert.equal(d.architecture_runs,60);assert.equal(d.verification.verified,630);
assert.equal(d.hannover.reduce((s,a)=>s+a.rows,0),13938284);
class Element {
 constructor(id){this.id=id;this.children=[];this.value='';this.textContent='';this.listeners={};}
 append(...children){this.children.push(...children)}
 replaceChildren(...children){this.children=children}
 addEventListener(k,f){this.listeners[k]=f}
}
const ids=['c09Overview','c09Case','c09Eps','c09Eta','c09Scope','c09Rows','h9Case','h9Eps','h9Status','h9Fit','h9Rows'];
const els=Object.fromEntries(ids.map(k=>[k,new Element(k)]));
els.c09Eps.value='0.05';els.c09Eta.value='0.01';els.h9Eps.value='0.05';
globalThis.document={getElementById:id=>els[id],createElement:id=>new Element(id)};
globalThis.fetch=async()=>({ok:true,json:async()=>d});
const {selection,historical}=await import('./sensitivity.js');
await new Promise(r=>setTimeout(r,0));
assert.equal(els.c09Case.children.length,15);assert.equal(els.c09Rows.children.length,4);
assert.match(els.c09Scope.textContent,/4 of 4/);
els.c09Eta.value='0.001';els.c09Eta.listeners.change();
assert.match(els.c09Scope.textContent,/1 of 4/);
assert.equal(els.c09Rows.children[1].children[3].textContent,'Not tested');
els.c09Eps.value='0.10';els.c09Eps.listeners.change();
assert.match(els.c09Scope.textContent,/0 of 4/);
els.c09Eta.value='0.01';els.c09Eta.listeners.change();
els.c09Case.value='F16_SpecialOddMSine2';els.c09Case.listeners.change();assert.match(els.c09Scope.textContent,/4 of 4/);
assert.equal(els.h9Rows.children.length,3);assert.equal(els.h9Case.children.length,3);
els.h9Case.value='Hannover_R7_fold1';els.h9Case.listeners.change();
assert.match(els.h9Status.textContent,/Full: Compatible/);
els.h9Eps.value='0.10';els.h9Eps.listeners.change();
assert.equal(els.h9Rows.children.length,3);
for(const a of d.audits)for(const e of ['0.01','0.05','0.10'])for(const eta of ['0.001','0.01','0.10']){
 const v=selection(d,a.case,e,eta);assert.equal(v.rows.length,4);
 assert.equal(v.rows.filter(x=>x.g).length,eta==='0.01'?4:e==='0.05'?1:0);
}
for(const a of d.hannover)for(const e of ['0.01','0.05','0.10'])assert.equal(historical(d,a.case,e).designs.length,3);
console.log('PASS C09 all 135 model controls, 9 Hannover controls and mock DOM interaction.');
