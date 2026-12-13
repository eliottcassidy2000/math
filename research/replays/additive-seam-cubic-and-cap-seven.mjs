import assert from 'node:assert/strict';
const dot=(a,b)=>{let x=a&b,p=0;while(x){x&=x-1;p^=1;}return p;};
const weights=new Set();let k24=0;
for(let pairs=0;pairs<=3;pairs++)for(let lin=0;lin<64;lin++){
 const q=x=>{let s=dot(lin,x);for(let i=0;i<pairs;i++)s^=((x>>(2*i))&1)*((x>>(2*i+1))&1);return s;};
 const U=Array.from({length:64},(_,i)=>i).filter(q);
 if(U.length)weights.add(U.length);
 if(U.length===24){
  k24++;assert.equal(pairs,2);assert.equal(lin>>4,0);
  for(let d=0;d<64;d++){const w=U.filter(h=>dot(d,h)).length;if(d>>4)assert.equal(w,12);else assert.equal(w%8,0);}
 }
}
assert.deepEqual([...weights].sort((a,b)=>a-b),[16,24,28,32,36,40,48]);
assert.equal(k24,10);
const length=(M)=>(31*M-6552)/2;
const allowed=new Set([0]);for(let s=1;s<=134;s++)if([32,48,56,60,62,63].some(g=>allowed.has(s-g)))allowed.add(s);
assert(!allowed.has(length(216))&&!allowed.has(length(220)));
assert.equal(64*(5-4)*(8-5),192);
console.log({nonzeroQuadraticWeights:[...weights].sort((a,b)=>a-b),k24,forbidden:[length(216),length(220)]});
