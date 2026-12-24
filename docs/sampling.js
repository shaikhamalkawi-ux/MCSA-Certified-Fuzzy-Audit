// Probability of hitting a fixed exclusion set by stratified random sampling.
export function hitProbability(lengths,counts,s){
 if(!Number.isInteger(s)||s<0||!lengths.length||lengths.length!==counts.length)throw Error("Invalid design");
 for(let i=0;i<lengths.length;i++){
  const n=lengths[i],b=counts[i];
  if(!Number.isInteger(n)||n<s||!Number.isInteger(b)||b<0||b>n)throw Error("Invalid stratum");
 }
 let logMiss=0;
 for(let i=0;i<lengths.length;i++){
  const n=lengths[i],b=counts[i];
  if(s>n-b)return 1;
  for(let j=0;j<Math.min(b,s);j++)logMiss+=Math.log1p(-Math.max(b,s)/(n-j));
 }
 return -Math.expm1(logMiss)||0
}
