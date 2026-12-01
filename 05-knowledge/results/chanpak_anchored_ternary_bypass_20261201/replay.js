"use strict";
const assert = require("node:assert/strict");
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}
function board(n,mask) {
 const a=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||(mask&1)){a[i]|=1<<j;}else{a[j]|=1<<i;}if(j!==i+1)mask>>=1;}return a;
}
function combine(B, profiles) {
  const R = B.map((r,i) => (r<<3) | profiles[i]);
  const A = [2,4,1];
  for(let a=0;a<3;a++) for(let b=0;b<B.length;b++)
    if (!(profiles[b]>>a&1)) A[a] |= 1<<(b+3);
  return A.concat(R);
}
function reverse(A,a,b) {
  A[a]^=1<<b;
  A[b]^=1<<a;
}
function near(j,k) {
  const n=j+k+3, A=Array(n);
  // Initialize from the transitive forward order.
  for(let i=0;i<n;i++) A[i]=((1<<n)-1)^((1<<(i+1))-1);
  reverse(A,0,n-2); reverse(A,j,n-1);
  return A;
}
function tower(B) {
 const n=B.length;
 const A=B.map(r=>r|(1<<n)|(1<<(n+1))).concat([1<<(n+1),0]);
 reverse(A,n-1,n+1);
 return A;
}
const finite=new Set(), small={};
for(let n=1;n<=6;n++)
 for(let m=0;m<2**((n-1)*(n-2)/2);m++){
   const A=board(n,m), H=h(A); finite.add(H);
   if(n===6 && [23,25,27,29].includes(H) && !small[H]) small[H]=A;
 }
assert.deepEqual([...finite].filter(H=>H<23).sort((a,b)=>a-b),[1,3,5,9,11,13,15,17,19]);
assert.equal(h([10,4,9,18,39,15]),23);
assert.equal(h([22,12,8,17,38,15]),25);
assert.equal(h([10,12,9,16,39,15]),27);
assert.equal(h([18,4,9,19,38,15]),29);
let seams=0;
for(let n=1;n<=4;n++)
 for(let m=0;m<2**((n-1)*(n-2)/2);m++) {
   const B=board(n,m), H=h(B);
   for(let x=0;x<8**n;x++){
     const W=Array.from({length:n},(_,i)=>(x>>(3*i))&7);
     const K=h(combine(B,W));
     if(W.every(p=>p===0||p===7)) assert.equal(K%3,0);
     else assert.ok(K>=5*H);
     seams++;
   }
 }
let towers=0;
for(let j=1;j<=5;j++) for(let k=0;k<=6;k++){
 const B=near(j,k);
 const H=2**j*3**k+(2**j+2)*2**k+1-2**(j-1)-Number(j===1);
 assert.equal(h(B),H); assert.equal(h(tower(B)),3*H+2**j); towers++;
}
console.log(JSON.stringify({finiteThrough6:[...finite].sort((a,b)=>a-b),small,seams,towers},null,2));
