'use strict';
const assert=require('node:assert/strict');
function data(p,D,b,s,l,K){const c=l%D;return [c,Math.max(0,K-b-s+1),(l-c)/D,K>=b];}
function intersect(p,a,b){if(!a[3]||!b[3])return true;return a[0]===b[0]&&(a[2]-b[2])%p**Math.min(a[1],b[1])===0;}
let seed=7265331,rng=m=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m;
for(let z=0;z<384;z++){
 const p=[5,17,641][rng(3)],D={5:4,17:8,641:64}[p],b=p===5?3:2,s=1;
 const rows=Array.from({length:8},()=>data(p,D,b,s,rng(350),rng(5)+1));
 let best=0;
 for(let mask=0;mask<256;mask++){
  const rr=rows.filter((_,i)=>mask>>i&1);
  if(rr.every(a=>rr.every(b=>intersect(p,a,b))))best=Math.max(best,rr.length);
 }
 const inert=rows.filter(a=>!a[3]).length;
 let load=0;
 for(const a of rows.filter(x=>x[3])){
  const n=rows.filter(b=>b[3]&&a[0]===b[0]&&b[1]<=a[1]&&intersect(p,a,b)).length;
  load=Math.max(load,n);
 }
 assert.equal(best,inert+load);
}
const bnk=Array.from({length:10},(_,i)=>data(641,64,2,1,64*i,2));
for(const a of bnk)for(const b of bnk)assert(intersect(641,a,b));
for(const a of bnk)assert(!intersect(641,a,data(641,64,2,1,1,2)));
console.log('384 bank audits and the 641 synchronized fixture pass');
