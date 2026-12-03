"use strict";
const assert = require("node:assert/strict");
const L=1_000_000;
for (const [A,expected,first] of [[5,50016,537],[9,60992,953]]) {
  const f=x=>A*x*x*(x-1)/2+x;
  const single=[];
  for(let x=1;f(x)<=L;++x)single.push(f(x));
  const P=s=>Array.from({length:Math.floor(s/2)},(_,i)=>f(i+1)+f(s-i-1));
  const hit=new Uint8Array(L+1);
  for(let s=2;3*(f(s>>1)+f((s+1)>>1))+1<=L;s++){
    const p=P(s);
    for(let a=p.length-1;a>=0;a--)for(let b=a;b>=0;b--)for(let c=b;c>=0;c--){
      const z=p[a]+p[b]+p[c]; if(z>=L)break;
      for(const u of single){if(z+u>L)break;hit[z+u]=1;}
    }
  }
  let extras=0, earliest=L+1;
  for(let s=3;;s+=2){
    const t=4*s-2, p=P(s), q=P(t);
    if(2*p.at(-1)+q.at(-1)+1>L)break;
    for(let a=0;a<p.length;a++)for(let b=a;b<p.length;b++)for(const v of q){
      const z=p[a]+p[b]+v;
      for(const u of single){const n=z+u;if(n>L)break;
        if(!hit[n]) {hit[n]=2; extras++;earliest=Math.min(earliest,n);}
      }
    }
  }
  assert.equal(extras,expected); assert.equal(earliest,first);
  assert.equal([1,2,1,2,5,5,1].map(f).reduce((a,b)=>a+b),first);
  console.log({A, extras, earliest});
}
const T=x=>x*(x*x-1)/6;
const N=11183, B=T(23)+T(24), roots=[];
for(let x=1;T(x)<=N;x++)if((N-2*B-T(x))%47===0)roots.push(x);
assert.deepEqual(roots,[24]);
assert.equal((N-2*B-T(24))/47,5);
assert.equal([14,33,23,25,9].map(T).reduce((a,b)=>a+b),N);
