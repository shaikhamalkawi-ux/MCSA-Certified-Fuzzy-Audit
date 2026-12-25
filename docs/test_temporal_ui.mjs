import assert from 'node:assert/strict';
import fs from 'node:fs';
const data=JSON.parse(fs.readFileSync(new URL('c08_summary.json',import.meta.url)));
class E {
 constructor(id){this.id=id;this.children=[];this.value='';this.textContent='';this.listeners={};}
 append(...children){this.children.push(...children)}
 replaceChildren(...children){this.children=children}
 addEventListener(k,fn){this.listeners[k]=fn}
}
const ids=['c08Case','c08Eps','c08Budget','c08Overview','c08Status','c08Scope','c08Rows','c08Fit'];
const elems=Object.fromEntries(ids.map(id=>[id,new E(id)]));elems.c08Eps.value='0.05';elems.c08Budget.value='128';
globalThis.document={getElementById:id=>elems[id],createElement:id=>new E(id)};
globalThis.fetch=async()=>({ok:true,json:async()=>data});
await import('./temporal.js');
await new Promise(r=>setTimeout(r,0));
assert.equal(elems.c08Case.children.length,15);
assert.equal(elems.c08Rows.children.length,3);
assert.match(elems.c08Status.textContent,/Incompatible/);
assert.match(elems.c08Scope.textContent,/128 per stratum/);
elems.c08Case.value='NanoDrone';elems.c08Case.listeners.change();
assert.match(elems.c08Status.textContent,/6 mandatory rows/);
elems.c08Budget.value='512';elems.c08Budget.listeners.change();
assert.match(elems.c08Scope.textContent,/512 per stratum/);
elems.c08Eps.value='0.01';elems.c08Eps.listeners.change();
assert.equal(elems.c08Rows.children.length,3);
console.log('PASS C08 mock DOM controls: fetch, all cases, dataset/budget/epsilon changes');
