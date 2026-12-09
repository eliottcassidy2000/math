"use strict";
// Exact Q(sqrt(5)) signs and realization of the three branches.
const assert=require("node:assert/strict");
const add=([a,b],[c,d])=>[a+c,b+d];
const neg=([a,b])=>[-a,-b];
const mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const norm=([a,b])=>a*a+a*b-b*b;
function sign([a,b]){
  const A=2n*a+b;
  if(!A)return Math.sign(Number(b));
  if(!b || (A>0n)===(b>0n))return A>0n?1:-1;
  return (A*A>5n*b*b ? A:b)>0n?1:-1;
}
const pw={ "-1":[-1n,1n],1:[0n,1n],3:[1n,2n] };
const lo=[2n,-1n],hi=[1n,0n];
const within=(x,a,b)=>sign(add(x,neg(a)))>0&&sign(add(b,neg(x)))>0;
function star(x,y){
 const β=mul(x,y);
 for(const k of [-1,0,1]){
  const t=mul(β,pw[1-2*k]);
  if(within(t,lo,hi))return [k,neg(t)];
 }
 throw Error("no seed");
}
function zeck(n){
 const v=[1n,2n];while(v.at(-1)<=n)v.push(v.at(-1)+v.at(-2));
 let b=0n,d=0,prev=false;
 for(let j=v.length-1;j>=0;j--)if(v[j]<=n){
  assert(!prev);n-=v[j];b+=j?v[j-1]:1n;d++;prev=true;
 }else prev=false;
 assert.equal(n,0n);return [b,d];
}
const seed=n=>[n,-zeck(n)[0]];
for(const [a,b,k,n] of [[6n,6n,-1,12n],[4n,6n,0,22n],[4n,4n,1,40n],[14n,19n,-1,88n]]){
  const [j,x]=star(seed(a),seed(b));
  assert.equal(k,j);assert.deepEqual(x,seed(n));assert.equal(norm(x),-norm(seed(a))*norm(seed(b)));
}
const id=seed(1n),a=seed(14n),b=seed(19n);
// Physical witness fibers for increasing powers of 11.
let prev=[id];for(let e=1;e<=5;e++){
 const m=11n**BigInt(e),next=prev.map(x=>star(x,a)[1]).concat([star(prev.at(-1),b)[1]]);
 assert.equal(new Set(next.map(x=>x.join(","))).size,e+1);
 for(const t of next){assert.equal(norm(t),-m);assert.deepEqual(t,seed(t[0]));}
 prev=next;
}
// Weighted Fibonacci paths and independent ternary positions agree at u=1,
// but not as functions of the fixed parameter u.
const N=300,F=[1,2];while(F.at(-1)<N)F.push(F.at(-1)+F.at(-2));
let A=Array(N+1).fill(0n),B=A.slice();A[0]=1n;
for(const f of F){const T=B.map((x,j)=>x+A[j]),C=B.map((x,j)=>j<f?0n:2n*A[j-f]);A=T;B=C;}
for(let n=0;n<=N;n++)assert.equal(A[n]+B[n],2n**BigInt(zeck(BigInt(n))[1]));
assert.equal(A[5]+B[5],2n); // ternary 12 uses two nonzero digits, weight 4
console.log("Three exact carries, golden seed lifts, and weighted Zeckendorf local factors passed.");
