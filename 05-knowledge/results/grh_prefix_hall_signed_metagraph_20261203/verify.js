"use strict";
const assert=require("node:assert/strict");
const replay=(a)=>a.reduce(([s,m],x)=>[s+x,Math.max(m,s+x)],[0,0]);
const merge=([s,m],[t,k])=>[s+t,Math.max(m,s+k)];
function hall(word,allow) {
  let cash=0,old=0, debt=0;
  for(let i=0;i<word.length;i++){
    const b=word[i], B=allow[i];cash+=B-old;old=B;
    if(b<0)cash-=b;
    else if(b>cash){debt+=b-cash;cash=0;}else cash-=b;
  }
  return debt;
}
for(let id=0;id<5**6;id++){
 let a=Array.from({length:6},(_,i)=>Math.floor(id/5**i)%5-2);
 const B=[0,1,1,2,2,3];
 const delta=B.map((x,i)=>x-(i?B[i-1]:0));
 const b=a.map((x,i)=>x-delta[i]);
 assert.equal(hall(a,B),replay(b)[1]);
 for(let k=0;k<=6;k++)assert.deepEqual(replay(b),merge(replay(b.slice(0,k)),replay(b.slice(k))));
}
for(const M of [4,8,16,32,64,128,256,512]){
 const q0=Array.from({length:M},(_,i)=>[M,-M,-M,M][i%4]);
 const q1=Array.from({length:M},(_,i)=>i<M/4||i>=3*M/4?M:-M);
 assert.deepEqual(q0.toSorted((a,b)=>a-b),q1.toSorted((a,b)=>a-b));
 const [A,B]=[q0,q1].map(q=>replay(q.map((x,i)=>x*(M+i))));
 assert.equal(A[0],0);assert.equal(B[0],0);
 assert.ok(A[1]<2*M*M);
 assert.ok(B[1]>=M**3/4);
}
const m=x=>(x%5+5)%5;
const mul=([a,b],[c,d])=>[m(a*c),m(a*d+b)];
const inv=([a,b])=>{const k=[1,1,3,2,4][a];return [k,m(-k*b)];};
const c=[4,0],t=[1,1];
const comm=mul(mul(mul(c,t),inv(c)),inv(t));
const trace=([a,b])=>[0,1,2,3,4].filter(x=>m(a*x+b)===x).length-1;
assert.deepEqual(comm,[1,3]);assert.equal(trace(comm),-1);assert.equal(trace([1,0]),4);
assert.deepEqual([1,2,3,4,5].map(k=>[1,m(k*comm[1])]),[[1,3],[1,1],[1,4],[1,2],[1,0]]);
console.log("Checked all 15,625 prefix words, eight same-inventory hostile blocks and the affine Artin obstruction.");
