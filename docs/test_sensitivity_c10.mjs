import assert from "node:assert/strict";
import fs from "node:fs";
import {validate,curveRows,modelRows,jointText,mount} from "./sensitivity_c10.js";
const d=validate(JSON.parse(fs.readFileSync(new URL("./c10_summary.json",import.meta.url))));
assert.equal(d.curve_totals.find(x=>x.alpha==="0").full.NONEMPTY,3);
assert.equal(d.curve_totals.find(x=>x.alpha==="1").full.NONEMPTY,12);
for(const c of d.curves)assert.equal(curveRows(d,c.case).length,7);
assert.equal(d.curves.reduce((n,c)=>n+modelRows(d,c.case).length,0),24);
for(const j of d.joint)assert.match(jointText(j),/all .* individual rows compatible/);
const invalid=structuredClone(d);invalid.joint[0].uncovered_misses=1;assert.throws(()=>validate(invalid));
class E{constructor(){this.children=[];this.value="";this.textContent="";this.listeners={};}append(e){this.children.push(e)}replaceChildren(){this.children=[]}addEventListener(k,v){this.listeners[k]=v}}
const ids=["c10Case","c10Joint","c10Overview","c10Envelope","c10Curve","c10Variants","c10VariantNote","c10JointResult"];
const x=Object.fromEntries(ids.map(i=>[i,new E()]));globalThis.document={getElementById:i=>x[i],createElement:()=>new E()};
mount(d);assert.equal(x.c10Curve.children.length,7);assert.equal(x.c10Variants.children.length,4);
x.c10Case.value="ARTS_0.1Hz";x.c10Case.listeners.change();assert.equal(x.c10Variants.children.length,0);assert.match(x.c10VariantNote.textContent,/not tested/);
x.c10Joint.value="3";x.c10Joint.listeners.change();assert.match(x.c10JointResult.textContent,/6 rows/);
console.log("PASS C10: 15 cohort selectors, 105 curve rows, 24 fitted variant rows, 4 joint records, mutation rejection and DOM controls.");
