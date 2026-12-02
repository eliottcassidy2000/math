"use strict";
const assert=require("node:assert/strict");
const F=n=>n%2===0?n/2:3*n+1;
const shortcut=n=>n%2===0?n/2:(3*n+1)/2;
function lengths(V,f){
 const S=new Set(V),done=new Set(),c=[];
 for(const v of S)if(!done.has(v)){
  const p=new Map();let x=v;
  while(S.has(x)&&!done.has(x)&&!p.has(x)){p.set(x,p.size);x=f(x);}
  if(p.has(x))c.push(p.size-p.get(x));
  for(const y of p.keys())done.add(y);
 }
 return c.sort((a,b)=>a-b);
}
const M=n=>Array.from({length:n},(_,i)=>[i+1,-i-1]).flat();
const hStrong=k=>5n**BigInt(Math.floor(k/3)-(+ (k%3!==1)))*BigInt(k%3===0?3:k%3===1?1:9);
const floor=L=>L.reduce((a,k)=>a*hStrong(Math.max(3,k)),1n);
for(const [b,L,h] of [[1,[],1n],[2,[2],3n],[4,[2,3],9n],[19,[2,3],9n],[20,[2,3,5],81n],[271,[2,3,5],81n],[272,[2,3,5,18],759375n]]){
 assert.deepEqual(lengths(M(b),F),L);assert.equal(floor(L),h);
}
assert.deepEqual(lengths(M(272),shortcut),[1,2,3,11]);
assert.equal(floor(lengths(M(272),shortcut)),6075n);
let a=27,j=0;const q=[];
while(a!==1){q.push(a);a=F(a);j++;}q.push(1);
assert.equal(j,111);
assert.deepEqual(lengths(q.slice(0,-1),F),[]);
assert.deepEqual(lengths(q,F),[3]);
function H(A){
 const n=A.length,N=1<<n,p=new Uint32Array(N*n);
 for(let i=0;i<n;i++)p[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(p[s*n+i])for(let j=0;j<n;j++)if(!(s&(1<<j))&&A[i][j])p[(s|1<<j)*n+j]+=p[s*n+i];
 return p.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
const A=Array.from({length:6},()=>Array(6).fill(0));
for(const p of [0,3])for(let i=0;i<3;i++)A[p+i][p+(i+1)%3]=1;
let least=Infinity;
for(let mask=0;mask<512;mask++){
 for(let i=0;i<3;i++)for(let j=3;j<6;j++){
  const b=(mask>>(3*i+j-3))&1;A[i][j]=b;A[j][i]=1-b;
 }
 least=Math.min(least,H(A));
}
assert.equal(least,9);
console.log("Verified signed and shortcut cycle thresholds, 27 orbit, and two-triangle minimum.");
