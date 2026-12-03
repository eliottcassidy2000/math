"use strict";
const A=require("node:assert/strict");
const C=(n,k)=>{if(n<k)return 0n;let v=1n;for(let j=1n;j<=k;j++)v=v*(n-j+1n)/j;return v;};
const S=(d,n)=>C(n+d-1n,d);
for(const [d,k,N,H] of [[12,4,"1819",25],[24,4,"20474",50],[60,6,"90858767",147],[420,7,"488761105565009",1089],[840,8,"6415993564871716253",2283],[30240,10,"176540613491580714904674165747840485724",88572]]){
 let total=0n,terms=0;
 for(let j=1;j<=k;j++){A.equal(d%j,0);A.equal(S(BigInt(d),BigInt(j+1)),S(BigInt(d),BigInt(j))*BigInt(1+d/j));total+=BigInt(d/j)*S(BigInt(d),BigInt(j));terms+=d/j;}
 A.equal(total,BigInt(N));A.equal(terms,H);
}
function local(p,a,r){
 const m=p**a,d=p-r;
 const V=[...new Set(Array.from({length:m},(_,n)=>Number(C(BigInt(n),BigInt(d))%BigInt(m))))];
 let mask=new Uint8Array(m);mask[0]=1;
 for(let k=1;;k++){
  const next=new Uint8Array(m);
  for(let j=0;j<m;j++)if(mask[j])for(const v of V)next[(j+v)%m]=1;
  mask=next;if(mask.every(x=>x))return k;
 }
}
for(const p of [3,5,7,11,13,17,19,23,29,37,59,61,101]){
 for(const r of [2,3,4])if(p>r){
   const k=r===2?(p-1)/2:r===3?Math.ceil((p+1)/3):Math.ceil((p+1)/6);
   A.equal(local(p,1,r),k);
   if(p<=13)A.equal(local(p,2,r),k);
 }
}
for(let m=3n;m<=12n;m++){
 const v=S(4n,m-2n)+6n*S(4n,m)+S(4n,m+2n)-4n*S(4n,m-1n)-4n*S(4n,m+1n);
 A.equal(v,1n);
}
const O=x=>(2n*x**3n+x)/3n;
A.equal(O(1n)+O(7n),232n);A.equal(O(5n)+O(6n),231n);
console.log("Mixed radix, prime powers, and unit packet assertions passed.");
