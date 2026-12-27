// C22 engineering adapter. Exact rational comparisons of supplied decimal strings.
// No fitting or sign certification is performed by the residual screen.
const abs=n=>n<0n?-n:n;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n};
function rational(n,d=1n){if(d===0n)throw Error('Zero denominator');if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
export function fraction(s){
 s=String(s).trim();let m=s.match(/^([+-]?\d+)\/(\d+)$/);
 if(m&&s.length<4096)return rational(BigInt(m[1]),BigInt(m[2]));
 m=s.match(/^([+-]?)(?:(\d+)(?:\.(\d*))?|\.(\d+))(?:[eE]([+-]?\d+))?$/);
 if(!m)throw Error('Expected a finite numeric value: '+s.slice(0,60));
 const q=m[2]||'0',p=m[3]??m[4]??'',exp=Number(m[5]||0);
 if(q.length+p.length>64||!Number.isInteger(exp)||Math.abs(exp)>30)throw Error('Numeric value outside supported decimal range');
 const k=exp-p.length,n=BigInt((m[1]==='-'?'-':'')+q+p);
 return k>=0?rational(n*10n**BigInt(k)):rational(n,10n**BigInt(-k));
}
const add=(a,b)=>rational(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const sub=(a,b)=>add(a,[-b[0],b[1]]);
const cmp=(a,b)=>{const c=a[0]*b[1]-b[0]*a[1];return c<0n?-1:c>0n?1:0};
const zero=[0n,1n];const max=(a,b)=>cmp(a,b)>=0?a:b;
export function approx(a){const [n,d]=a;return Number(n)/Number(d)}
export function asExact(a){return a[1]===1n?String(a[0]):a.join('/')}
function nonnegative(x){const a=fraction(x);if(cmp(a,zero)<0)throw Error('Tolerance, prediction budget and radius must be nonnegative.');return a}
export function evaluateCard(bounds,tau,xi) {
 const t=nonnegative(tau),x=nonnegative(xi),l=fraction(bounds.feasibility.lower),u=fraction(bounds.feasibility.upper);
 if(cmp(l,zero)<0||cmp(l,u)>0)throw Error('Invalid feasibility bracket.');
 const losses=bounds.loss;
 for(const s of ['1','-1']){const a=losses[s];if(!['infinite','finite','open'].includes(a.kind))throw Error('Invalid loss type');if(a.kind==='finite'&&(cmp(fraction(a.lower),l)<0||cmp(fraction(a.lower),fraction(a.upper))>0))throw Error('Invalid loss bracket');}
 const protects=(s,rad)=>losses[s].kind==='infinite'||(losses[s].kind==='finite'&&cmp(add(t,rad),fraction(losses[s].lower))<0);
 function sign(rad){const p=protects('1',rad),n=protects('-1',rad);if(p&&n)throw Error('Inconsistent signs');return p?'POSITIVE':n?'NEGATIVE':'UNRESOLVED'}
 const gate=cmp(t,u)>=0?'COMPATIBLE':cmp(t,l)<0?'INCOMPATIBLE':'UNRESOLVED';
 let nominal=gate==='COMPATIBLE'?sign(zero):gate==='INCOMPATIBLE'?'WITHHELD':'UNRESOLVED';
 if(gate==='COMPATIBLE'&&nominal==='UNRESOLVED'&&['1','-1'].every(s=>losses[s].kind==='finite'&&cmp(fraction(losses[s].upper),t)<=0))nominal='NO_UNIQUE_STRICT_SIGN';
 const robust_gate=cmp(t,add(u,x))>=0?'ALL_COMPATIBLE':cmp(t,max(zero,sub(l,x)))<0?'ALL_INCOMPATIBLE':'NOT_CERTIFIED';
 const robust_sign=robust_gate==='ALL_COMPATIBLE'?sign(x):robust_gate==='ALL_INCOMPATIBLE'?'WITHHELD':'UNRESOLVED';
 return {gate,sign:nominal,robust_gate,robust_sign};
}
export function parseCSV(text){
 text=text.replace(/^\uFEFF/,'');let rows=[],row=[],cell='',quoted=false,closed=false;
 for(let i=0;i<text.length;i++){
  const ch=text[i];
  if(quoted){if(ch==='"'){if(text[i+1]==='"'){cell+='"';i++}else{quoted=false;closed=true}}else cell+=ch;continue}
  if(ch==='"'&&!cell&&!closed){quoted=true;continue}
  if(ch===','||ch==='\n'||ch==='\r'){row.push(cell);cell='';closed=false;if(ch!==','){if(ch==='\r'&&text[i+1]==='\n')i++;if(row.some(v=>v.trim()!==''))rows.push(row);row=[]}continue}
  if(closed||ch==='"')throw Error('Invalid CSV quoting.');
  cell+=ch;
 }
 if(quoted)throw Error('Unclosed CSV quote.');
 row.push(cell);if(row.some(v=>v.trim()!==''))rows.push(row);
 return rows;
}
export function screenRows(rows,tau,epsilon,xi){
 const t=nonnegative(tau),e=nonnegative(epsilon),x=nonnegative(xi);
 if(rows.length<2||rows.length>100001)throw Error('Use 1–100,000 complete data rows plus a header.');
 const h=rows[0].map(v=>String(v).trim().toLowerCase());
 if(!h.includes('measured')||!h.includes('predicted')||new Set(h).size!==h.length)throw Error('Unique column headers measured and predicted are required.');
 const im=h.indexOf('measured'),ip=h.indexOf('predicted'),ii=h.indexOf('id');
 let R=zero, worst='',mandatory=0;
 for(let i=1;i<rows.length;i++){
  const row=rows[i];if(row.length!==h.length)throw Error('Missing or extra cells at data row '+i);
  let r;try{const d=sub(fraction(row[im]),fraction(row[ip]));r=[abs(d[0]),d[1]]}catch(err){throw Error('Data row '+i+': '+err.message)}
  if(i===1||cmp(r,R)>0){R=r;worst=ii<0?String(i):row[ii]||String(i)}
  if(cmp(r,add(t,e))>0)mandatory++;
 }
 const nominal=cmp(R,t)<=0?'COMPATIBLE':cmp(R,add(t,e))>0?'INCOMPATIBLE':'NEEDS_SOLVER';
 const robust=cmp(add(R,x),t)<=0?'ALL_COMPATIBLE':cmp(sub(R,x),add(t,e))>0?'ALL_INCOMPATIBLE':'NOT_CERTIFIED';
 return {rows:rows.length-1,R:asExact(R),worst:String(worst),mandatory,nominal,robust,lower:asExact(max(zero,sub(R,e))),upper:asExact(R)};
}
// Read ordinary non-encrypted .xlsx ZIP archives; no external network requests.
// Only the first worksheet; no formula cells, merged cells or macros. Limits prevent runaway expansion.
export async function parseXlsx(buffer){
 if(buffer.byteLength>10*1024*1024)throw Error('Workbook exceeds 10 MB.');
 const dv=new DataView(buffer),bytes=new Uint8Array(buffer),u16=p=>dv.getUint16(p,true),u32=p=>dv.getUint32(p,true);
 let end=-1;
 for(let p=bytes.length-22;p>=Math.max(0,bytes.length-65557);p--)if(u32(p)===0x06054b50&&p+22+u16(p+20)===bytes.length){end=p;break}
 if(end<0||u16(end+4)||u16(end+6)||u16(end+8)!==u16(end+10))throw Error('Not a supported XLSX ZIP.');
 let pos=u32(end+16);const entries=new Map(),decoder=new TextDecoder(),count=u16(end+10);if(count>500)throw Error('Too many ZIP entries.');
 for(let i=0;i<count;i++){
  if(u32(pos)!==0x02014b50)throw Error('Invalid XLSX directory.');
  const flags=u16(pos+8),method=u16(pos+10),compressed=u32(pos+20),size=u32(pos+24),nameLen=u16(pos+28),extra=u16(pos+30),comment=u16(pos+32),offset=u32(pos+42);
  const name=decoder.decode(bytes.subarray(pos+46,pos+46+nameLen));if(entries.has(name))throw Error('Duplicate ZIP entry.');
  entries.set(name,{flags,method,compressed,size,offset});pos+=46+nameLen+extra+comment;
 }
 async function xml(name,optional=false){
  const z=entries.get(name);if(!z){if(optional)return null;throw Error('Missing workbook component '+name)}
  if(z.flags&1||z.size>30*1024*1024||z.compressed>bytes.length||u32(z.offset)!==0x04034b50)throw Error('Unsupported ZIP entry.');
  const start=z.offset+30+u16(z.offset+26)+u16(z.offset+28);if(start+z.compressed>bytes.length)throw Error('Broken ZIP entry.');
  let raw=bytes.slice(start,start+z.compressed);
  if(z.method===8){
   const stream=new Blob([raw]).stream().pipeThrough(new DecompressionStream('deflate-raw'));const reader=stream.getReader();let chunks=[],total=0;
   while(true){const {done,value}=await reader.read();if(done)break;total+=value.length;if(total>30*1024*1024||total>z.size){await reader.cancel();throw Error('Workbook entry too large.')}chunks.push(value)}
   raw=new Uint8Array(total);let p=0;for(const c of chunks){raw.set(c,p);p+=c.length}
  }else if(z.method!==0)throw Error('Unsupported Excel compression.');
  if(raw.length!==z.size)throw Error('Broken workbook entry.');
  const str=decoder.decode(raw);if(/<!DOCTYPE|<!ENTITY/i.test(str))throw Error('Unsupported XML declarations.');
  const doc=new DOMParser().parseFromString(str,'application/xml');if(doc.getElementsByTagName('parsererror').length)throw Error('Broken workbook XML.');return doc;
 }
 const tags=(d,n)=>Array.from(d.getElementsByTagNameNS('*',n));
 const wb=await xml('xl/workbook.xml'), rel=await xml('xl/_rels/workbook.xml.rels'), sh=tags(wb,'sheet')[0];if(!sh)throw Error('No worksheet.');
 const rid=sh.getAttributeNS('http://schemas.openxmlformats.org/officeDocument/2006/relationships','id')||sh.getAttribute('r:id');
 const target=tags(rel,'Relationship').find(v=>v.getAttribute('Id')===rid)?.getAttribute('Target');
 if(!target||target.includes('..')||target.includes('://'))throw Error('Unsupported worksheet path.');
 const path=target.startsWith('/')?target.slice(1):'xl/'+target;
 const data=await xml(path),ss=await xml('xl/sharedStrings.xml',true);
 const shared=ss?tags(ss,'si').map(s=>tags(s,'t').map(t=>t.textContent).join('')):[];
 if(tags(data,'mergeCell').length)throw Error('Merged cells are unsupported; use a plain data table.');
 const rows=[];let width=0;
 for(const r of tags(data,'row')){
  const row=[];for(const c of tags(r,'c')){
   const ref=c.getAttribute('r'),m=ref?.match(/^([A-Z]{1,3})\d+$/);if(!m)throw Error('Invalid cell reference.');
   let j=0;for(const ch of m[1])j=j*26+ch.charCodeAt(0)-64;j--;
   if(j>255)throw Error('Too many worksheet columns.');
   if(tags(c,'f').length)throw Error('Formula cells are not accepted; paste values into Excel first.');
   const typ=c.getAttribute('t')||'n',v=tags(c,'v')[0]?.textContent||'';
   if(typ==='s'){if(!/^\d+$/.test(v)||Number(v)>=shared.length)throw Error('Invalid shared string.');row[j]=shared[Number(v)]}
   else if(typ==='inlineStr')row[j]=tags(c,'t').map(t=>t.textContent).join('');
   else if(['n','str'].includes(typ))row[j]=v;else throw Error('Unsupported Excel cell type '+typ);
  }
  if(row.some(v=>v?.trim())){if(!rows.length)width=row.length;if(row.length>width)throw Error('Worksheet contains cells beyond header columns.');rows.push(Array.from({length:width},(_,i)=>row[i]??''))}
  if(rows.length>100001)throw Error('Too many rows.');
 }
 return rows;
}
