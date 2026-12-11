'use strict';
const assert=require('node:assert/strict');
const parts=(n,c=n)=>n===0?[[]]:Array.from({length:Math.min(n,c)},(_,j)=>j+1).flatMap(j=>parts(n-j,j).map(a=>[j,...a]));
function rank(rows,n){
  const piv=Array(n).fill(0n);let r=0;
  for(let x of rows) while(x){
    const j=x.toString(2).length-1;
    if(!piv[j]){piv[j]=x;r++;break;}x^=piv[j];
  }return r;
}
let seed=318517939;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
function draw(n){let bits=0n;for(let i=0;i<n;i++)if(rnd()>>>(16+(i%16))&1)bits|=1n<<BigInt(i);return bits;}
let cases=0,triesMax=0;
for(let n=1;n<=14;n++)for(const shape of parts(n)){
 let heads=0n, tails=0n,k=0;
 for(const l of shape){heads|=1n<<BigInt(k);k+=l;tails|=1n<<BigInt(k-1);}
 const clip=(1n<<BigInt(n))-1n;
 for(let t=1;t<=shape[0]+1;t++){
  const m=Math.max(shape.length,Math.ceil(n/t));
  let accepted=0,draws=0;
  while(true){
   const rows=Array.from({length:m},()=>draw(n));draws++;
   if(rank(rows.map(x=>x&heads),n)!==shape.length){assert.ok(draws<10000);continue;}
   const reads=[];accepted++;
   for(let x of rows) for(let i=0;i<t;i++){reads.push(x);x=((x&~tails)<<1n)&clip;}
   if(rank(reads,n)===n)break;
   assert.ok(draws<10000);
  }
  triesMax=Math.max(triesMax,accepted);cases++;
 }
}
console.log({cases,triesMax});
