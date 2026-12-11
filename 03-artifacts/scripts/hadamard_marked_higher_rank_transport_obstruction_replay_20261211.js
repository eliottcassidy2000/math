'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,n)=>((a%n)+n)%n;
function transports(r,C){
 const E=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>+(i===j)));
 const T=(v,w)=>E.map((row,i)=>row.map((x,j)=>x+v[i]*w[j]));
 const out=[];
 for(let i=0;i<r-1;i++)out.push(T(E[(i+1)%(r-1)],E[i].map((x,j)=>x-E[r-1][j])));
 out.push(T(E[0].map((x,j)=>x-E[1][j]),E[0].map((_,j)=>j===r-1?C-r+1:1)));
 return out;
}
function stable(A,g,d){
 const v=A.map(row=>row.reduce((s,x,i)=>s+x*g[i],0));
 return v.every((x,i)=>mod(x-v[v.length-1]*g[i],d)===0);
}
for(let r=3;r<=5;r++)for(let C=2;C<=10;C++){
 const bank=transports(r,C);
 for(let d=2;d<=11;d++){
  let count=0;
  function scan(g){
   if(g.length===r-1){if(bank.every(A=>stable(A,g.concat(1),d)))count++;return;}
   for(let u=1;u<d;u++)if(gcd(u,d)===1)scan(g.concat(u));
  }
  scan([]);assert.equal(count,+(C%d===0));
 }
 for(let i=0;i<r;i++){
  const g=Array(r).fill(1);if(i<r-1)g[i]=1-C;
  assert(bank.every((A,j)=>i===j||stable(A,g,101)));
 }
}
console.log('270 exhaustive finite phase checks and proper-subbank unit lifts');
