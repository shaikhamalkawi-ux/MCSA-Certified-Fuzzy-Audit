import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {evaluateCard,parseCSV,screenRows,fraction,asExact} from './practical-core.js';
const ex=JSON.parse(fs.readFileSync(new URL('practical_examples.json',import.meta.url)));
test('archived exact bounds reproduce all ten scenario decisions',()=>{let n=0;for(const e of ex)for(const s of e.scenarios){assert.deepEqual(evaluateCard(e.bounds,s.tau,s.xi),s.decisions);n++}assert.equal(n,10)});
const rows=parseCSV('id,measured,predicted\r\n"a,1",100,101\r\nb,110,100\r\nc,105,104\r\n');
test('screen record gate boundaries',()=>{
 assert.equal(screenRows(rows,'10','2','0').nominal,'COMPATIBLE');
 assert.equal(screenRows(rows,'8','2','0').nominal,'NEEDS_SOLVER');
 assert.equal(screenRows(rows,'7.9999','2','0').nominal,'INCOMPATIBLE');
 assert.equal(screenRows(rows,'8','2','0').mandatory,0);
 assert.equal(screenRows(rows,'7.9999','2','0').mandatory,1);
 assert.equal(screenRows(rows,'11','2','1').robust,'ALL_COMPATIBLE');
 assert.equal(screenRows(rows,'6','2','1').robust,'ALL_INCOMPATIBLE');
 assert.equal(screenRows(rows,'7','2','1').robust,'NOT_CERTIFIED');
 assert.equal(screenRows(rows,'7','2','1').worst,'b');
 assert.equal(asExact(fraction('-.125')),'-1/8');
});
test('invalid numerical inputs fail closed',()=>{
 for(const s of ['measured,predicted\n1,NaN','measured,predicted\n1,','measured,predicted\n1','measured,measured,predicted\n1,2,3','x,y\n1,2','measured,predicted\n1,Infinity']){
  assert.throws(()=>screenRows(parseCSV(s),'1','0','0'))
 }
 assert.throws(()=>screenRows(rows,'-1','2','0'));assert.throws(()=>parseCSV('"unclosed'));
});
