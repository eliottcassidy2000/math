// Project 11 source note:
// https://github.com/eliottcassidy2000/absolute-shtuka/blob/b8d2cde1fee856d4c7227bb2127575538fc2dedc/sources/project11-roth-three-carriers-and-prime-field-descent.md
const q=3, mod=x=>(x%q+q)%q;
const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a};
function rem(f,g) {
  const a=f.slice();
  while(a.length>=g.length) {
    const d=a.length-g.length,s=a.at(-1);
    for(let j=0;j<g.length;j++) a[d+j]=mod(a[d+j]-s*g[j]);
    trim(a);
  }
  return a;
}
function digits(n,d) {
  return Array.from({length:d},()=>{const v=n%q;n=(n-v)/q;return v});
}
const factors=[[-1,1],[1,0,1],[1,2,0,1],[1,2,0,0,0,1]];
for(const f of factors) {
  for(let j=1;j<=Math.floor((f.length-1)/2);j++)
    for(let k=0;k<q**j;k++)
      if(rem(f.map(mod),[...digits(k,j),1]).length===0) throw Error("reducible residual factor");
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const degrees=factors.map(f=>f.length-1);
const rank=degrees.reduce((a,b)=>a+b,0);
const splitDegree=degrees.reduce((a,b)=>a*b/gcd(a,b),1);
if(rank!==11||splitDegree!==30) throw Error("wrong carrier");
const evalF=(f,x)=>f.reduceRight((a,c)=>a*x+BigInt(c),0n);
const ord3=(x)=>{let n=0;while(x%3n===0n){x/=3n;n++}return n};
for(let j=1;j<=12;j++){
  const x=1n+3n**BigInt(j);
  const v=ord3(factors.reduce((P,f)=>P*evalF(f,x),1n));
  if(v!==j) throw Error("unique rational mark missed a digit");
}
console.log({rank,splitDegree,uniqueRationalBranchPrecisionTests:12});
