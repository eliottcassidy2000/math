"use strict";
const assert = require("node:assert/strict");
const mul = (a,b) => {
  const x=Array(a.length+b.length-1).fill(0);
  for(let i=0;i<a.length;i++) for(let j=0;j<b.length;j++) x[i+j]+=a[i]*b[j];
  return x;
};
const two = m => Array.from({length:m+1},(_,i)=>i===0?1:i===m?-1:0);
let checked=0;
for(let A=2;A<=256;A++) for(let B=1;B<A;B++){
  let p=1n;
  for(let i=0;i<A-B;i++) p ^= p<<1n;
  p ^= p<<BigInt(B);
  assert.equal(p===(1n^(1n<<BigInt(A))), (A&(A-1))===0 && (B&(B-1))===0);
  checked++;
}
for(let e=0;e<=8;e++){
  let C=two(1<<e), steps=[], marks=[0];
  function step(Q){
    let v=0;
    const divided=C.slice(0,-1).map(x=>v+=x);
    assert.equal(divided.length,Q.length);
    for(let j=0;j<Q.length;j++) assert.equal(Math.abs(divided[j]),Math.abs(Q[j]));
    steps.push(divided.map((x,j)=>x===0?1:-Q[j]/x));
    C=Q;
  }
  function remove(r,Q){
    let t=Q;
    for(let s=0;s<r;s++) t=mul(t,two(1<<s));
    step(t);
    for(let s=0;s<r;s++){
      let tail=Q;
      for(let z=s+1;z<r;z++) tail=mul(tail,two(1<<z));
      remove(s,tail);
    }
  }
  for(let k=e-1;k>=0;k--){
    const Q=two(1<<k);
    let w=Q;
    for(let s=0;s<k;s++) w=mul(w,two(1<<s));
    step(w);
    for(let s=0;s<k;s++){
      let tail=Q;
      for(let z=s+1;z<k;z++) tail=mul(tail,two(1<<z));
      remove(s,tail);
    }
    marks.push(steps.length);
  }
  let b=[1n,2n];
  for(let k=steps.length-1;k>=0;k--){
    const a=[0n];
    for(let j=0;j<b.length;j++) a.push(a.at(-1)+BigInt(steps[k][j])*b[j]);
    const m=a.reduce((t,x)=>x<t?x:t,0n);
    b=a.map(x=>x+1n-m);
  }
  for(let k=0;k<=steps.length;k++){
    if(marks.includes(k)) assert.ok([1n,-1n].includes(b[0]-b.at(-1)));
    b=b.slice(1).map((x,i)=>x>b[i]?x-b[i]:b[i]-x);
    assert.ok(b.every(x=>x>0n));
  }
  assert.equal(marks.length,e+1);
  console.log({e,folds:steps.length,collidingReads:marks.length});
}
console.log({checkedBinaryIdentities:checked});
