"use strict";
// F_2, two probe variables, each exponent < 4. Coefficient bit i+4j.
const q=4,n=16, minimum=Array(n).fill(n), witness=Array(n).fill(0);
function rank(rows) {
  const piv=Array(n).fill(0);let k=0;
  for(let a of rows) while(a) {
    const i=31-Math.clz32(a);
    if(piv[i])a^=piv[i];else {piv[i]=a;k++;break;}
  }
  return k;
}
const sum=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>{
  const i=(a%q)+(b%q),j=(a>>2)+(b>>2);
  return i<q&&j<q?i+q*j:-1;
}));
function rows(mask) {
  return sum.map(s=>s.reduce((a,k,b)=>k>=0&&((mask>>k)&1)?a|(1<<b):a,0));
}
for(let mask=1;mask<1<<n;mask++) {
  const r=rank(rows(mask));
  for(let a=1;a<n;a++) if(((mask>>a)&1)&&r<minimum[a]) {
    minimum[a]=r; witness[a]=mask;
  }
}
const table=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>i+j?minimum[i+q*j]-2:null));
const fixed=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>i+j?rank(rows(1<<(i+q*j)))-2:null));
if(JSON.stringify(table)!==JSON.stringify([[null,0,1,2],[0,1,2,6],[1,2,7,10],[2,6,10,14]]))throw Error("free rank table "+JSON.stringify(table));
console.log({table,fixed,witness:witness.map(x=>x.toString(16))});
