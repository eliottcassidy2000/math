"use strict";
const assert = require("node:assert/strict");

function root(n, k) {
  assert(n >= 0n && k > 0n);
  if (n < 2n) return n;
  let a = 0n, b = 1n << ((BigInt(n.toString(2).length) + k - 1n) / k);
  while (b - a > 1n) {
    const m = (a + b) / 2n;
    if (m ** k <= n) a = m; else b = m;
  }
  return a;
}
const abs = x => x < 0n ? -x : x;
const lg = x => BigInt(x.toString(2).length - 1);
function f(n) {
  let p = 0n, z = 0n;
  for (const bit of n.toString(2)) {
    if (bit === "0") z += p + p % 2n;
    p = 2n * p + BigInt(bit);
  }
  return z;
}
const L = (a, b) => 140n + 1280n*a*b + 287n*a + 353n*b + 29n*(f(a)+f(b));
const A = 2560n, B = 603n, C = 735n;
function parameters(X, i, j, padding) {
  const k = lg(X)*i/j - padding;
  assert(k > 0n);
  const D = 1n << k, W = root(D*(root(X,2n)+1n),2n)+1n;
  return {D,W};
}
function peak(m, N) {
  const s = A*m+B+C;
  return s*s - 4n*(A*(2n*N-280n)+B*C);
}
function band(N,D) {
  const r = root(4n*(A*(2n*N-280n)+B*C),2n);
  let m = ((r-B-C)/A/D)*D+D-1n;
  if (peak(m,N)<0n) m+=D;
  assert(peak(m,N)>=0n && peak(m-D,N)<0n);
  return m+D;
}
function cross(N,m,W) {
  let hi = (A*m+B-C)/(2n*A), lo = hi-W;
  assert(lo>0n && hi<m && L(lo,m-lo)<=N && N<L(hi,m-hi));
  while (hi-lo>1n) {
    const a = (hi+lo)/2n;
    if (L(a,m-a)>N) hi=a; else lo=a;
  }
  return {a:hi,b:m-hi,lower:L(hi,m-hi),previous:L(lo,m-lo)};
}
function decode(h,p,q) {
  const N=root(h**p,q), X=1n<<lg(N);
  const {D,W}=parameters(X,3n*p-4n*q,2n*p,28n);
  const m=band(N,D), o=cross(N,m,W);
  const {lower,a,b,previous}=o;
  assert(previous<=N && lower>N && lower%2n===1n);
  const jump=lower-previous;
  if (a%D!==0n) assert(jump<5000n*W);
  else assert(jump<5000n*(root(X,2n)/D+W));
  return {...o, boundary:a%D===0n, fits:(lower+3n)**q<(h+1n)**p};
}
let rng=7n;
function random(bits) {
  let h=0n;
  for(let j=0;j<bits;j+=64){
    rng=(6364136223846793005n*rng+1442695040888963407n)%(1n<<64n);
    h=(h<<64n)|rng;
  }
  return (1n<<BigInt(bits)) | (h% (1n<<BigInt(bits))) | 1n;
}
for(const [p,q] of [[3n,2n],[13n,9n]]) {
  let smallest, tested=0, fits=0;
  for(const bits of [384,512,768,1024]){
    let count=0;
    for(let i=0;i<16;i++){
      const h=random(bits), o=decode(h,p,q);
      tested++;
      if(o.fits){
        count++; fits++;
        if(smallest===undefined || h<smallest.h) smallest={h, lower:o.lower, upper:o.lower+2n, a:o.a, b:o.b};
      }
    }
    console.log({p,q,bits,count});
  }
  assert(p===3n ? fits===tested : fits>0);
  console.log({p,q,tested,fits,example:smallest && {parentBits:smallest.h.toString(2).length, order:smallest.a.toString(2).length+smallest.b.toString(2).length+9}});
}
// Plant targets in actual quotient jumps.  Going through this branch is
// not itself a failed power-shell test: the target need not be a power floor.
let plants = 0;
for(let t=170n;t<=330n;t+=10n){
  const X = 2n**t, {D,W}=parameters(X,1n,8n,4n);
  const mo = band(X+X/3n,D);
  for(let m=mo; m<mo+3n*D;m+=D) {
    const max2 = m => 280n + ((A*m+B+C)**2n-4n*B*C)/(4n*A);
    const target=(max2(m-D)+max2(m-2n*D))/4n;
    const base=cross(target,m,W).a/D*D;
    for(let a=base-4n*D;a<=base+4n*D;a+=D){
      const before=L(a-1n,m-a+1n), after=L(a,m-a);
      if(after-before<10n*W) continue;
      const N=(before+after)/2n;
      if(band(N,D)!==m)continue;
      const z=cross(N,m,W);
      assert.equal(z.a,a);
      plants++;
    }
  }
}
assert(plants>0);
console.log({plants});
