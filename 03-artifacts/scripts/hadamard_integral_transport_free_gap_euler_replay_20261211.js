'use strict';
const assert=require('node:assert/strict');
const divs=n=>Array.from({length:n},(_,j)=>j+1).filter(j=>n%j===0);
const map=new Map();
for(const b of divs(6))for(const a of divs(12/b))for(const c of divs(18/b)){
 const h=a*b*c;map.set(h,1+(map.get(h)||0));
}
assert.equal([...map.values()].reduce((a,b)=>a+b),64);
assert.equal(Math.max(...map.keys()),216);
const period=Array.from({length:216},(_,i)=>[...map].reduce((s,[h,m])=>s+((i+1)%h===0?m:0),0));
for(const d of divs(216).filter(d=>d<216))assert(period.some((v,i)=>v!==period[(i+d)%216]));
for(let N=1;N<=800;N++){
 let k=0;
 for(const a of divs(N))for(const b of divs(N/a))for(const c of divs(N/(a*b)))k+=+(12%(a*b)===0 &&18%(b*c)===0);
 assert.equal(k,period[(N-1)%216]);
}
console.log('64 glues; exact period 216; 800 full-level counts');
