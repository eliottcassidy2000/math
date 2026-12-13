"use strict";
const par=n=>{let b=0;while(n){b^=1;n&=n-1}return b};
const pop=n=>{let b=0;while(n){b++;n&=n-1}return b};
function degree(f,d){
 let a=f.slice();for(let j=0;j<d;j++)for(let x=0;x<a.length;x++)if(x>>j&1)a[x]^=a[x^(1<<j)];
 return a.reduce((m,b,j)=>b?Math.max(m,pop(j)):m,-1);
}
const N=[]; 
for(let d=2;d<=5;d++){
 let q=1<<d,total=0;
 for(let a=0;a<q;a++)for(let l=0;l<q;l++){
   // Difference along the free bit forces g(u)=1_[u=0]+1+a(u).
   const g=Array.from({length:q},(_,u)=>+(u===0)^1^par(a&u));
   // Equality at v=0 would require this function to be a quadratic.
   const want=Array.from({length:q},(_,u)=>+(u!==0)^(g[u]&par(l&u)));
   if(degree(want,d)<=2)total++;
 }
 N.push(total);
}
if(String(N)!=="16,0,0,0")throw Error(N);
// Independently check mixed moment vs ANF degree for all zero-fixed shears on four base bits.
let census=[0,0];
for(let mask=0;mask<32768;mask++){
 const e=5,q=32,g=Array.from({length:16},(_,i)=>i?mask>>(i-1)&1:0),mom=Array(5).fill(0), maxDegree=Math.max(1,degree(g,4));
 for(let x=0;x<q;x++){
   const y=x^(g[x&15]<<4);
   for(let i=0;i<e;i++)if(x>>i&1)mom[i]^=y;
 }
 const zero=mom.every(m=>m===0);
 if(zero!==(maxDegree<=3))throw Error("moment/degrees");
 census[+!zero]++;
}
if(String(census)!=="16384,16384")throw Error(census);
console.log({quadraticCounts:N,momentCensus:census});
