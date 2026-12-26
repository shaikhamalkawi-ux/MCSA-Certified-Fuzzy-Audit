import test from 'node:test';import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';import {decimal} from './math.js';
import {classify,caseReport,importedCard} from './benchmark.js';
const data=JSON.parse(readFileSync(new URL('./benchmark.json',import.meta.url)));
test('all 4320 exact browser decisions match public oracle',()=>{
 let calls=0,nom=0,total=0;
 for(const c of data.cases)for(let j=0;j<2;j++)for(const t of data.tau)for(const x of data.xi){
  const r=caseReport(c,j,t,x);const s=r.decisions;
  const T=decimal(t),X=decimal(x),F=decimal(r.oracle_f),P=r.oracle_loss[0],N=r.oracle_loss[1];
  const pos=(v,rad)=>v===null||T.add(rad).cmp(decimal(v))<0;
  const g=T.cmp(F)>=0?'COMPATIBLE':'INCOMPATIBLE';
  const ns=g==='INCOMPATIBLE'?'WITHHELD':pos(P,decimal(0))?'POSITIVE':pos(N,decimal(0))?'NEGATIVE':'NO_UNIQUE_STRICT_SIGN';
  const rg=T.cmp(F.add(X))>=0?'ALL_COMPATIBLE':T.add(X).cmp(F)<0?'ALL_INCOMPATIBLE':'NOT_CERTIFIED';
  const rs=rg==='ALL_INCOMPATIBLE'?'WITHHELD':rg!=='ALL_COMPATIBLE'?'UNRESOLVED':pos(P,X)?'POSITIVE':pos(N,X)?'NEGATIVE':'UNRESOLVED';
  assert.deepEqual(s,{gate:g,sign:ns,robust_gate:rg,robust_sign:rs});
  if(['POSITIVE','NEGATIVE'].includes(s.robust_sign)){calls++;assert.equal(s.sign,s.robust_sign)}
  if(x==='0'&&['POSITIVE','NEGATIVE'].includes(s.sign))nom++;
  total++;
 }
 assert.equal(total,4320);assert.equal(calls,1136);assert.equal(nom,580)
});
test('strict boundary, exact fractions and invalid bounds',()=>{
 const b={feasibility:{lower:'1/2',upper:'1/2'},loss:{'1':{kind:'finite',lower:'3/2',upper:'3/2'},'-1':{kind:'finite',lower:'1/2',upper:'1/2'}}};
 assert.equal(classify(b,'1','1/4').robust_sign,'POSITIVE');assert.equal(classify(b,'1','1/2').robust_sign,'UNRESOLVED');assert.equal(classify(b,'3/2','0').sign,'NO_UNIQUE_STRICT_SIGN');assert.throws(()=>classify(b,'-1','0'));
 const m={schema:'mcsa-audit-card/1.0',model_sha256:'sample',bounds:b,features:['x'],tau:'1',xi:'1/4',decisions:classify(b,'1','1/4')};
 assert.ok(importedCard(m).notice.includes('NOT'));assert.deepEqual(importedCard({...m,schema:'mcsa-audit-card/1.1'}).decisions,m.decisions);assert.throws(()=>importedCard({...m,schema:'mcsa-audit-card/2.0'}));assert.throws(()=>importedCard({...m,decisions:{...m.decisions,sign:'NEGATIVE'}}));
});
