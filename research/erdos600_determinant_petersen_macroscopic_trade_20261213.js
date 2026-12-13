#!/usr/bin/env node
const assert=require('node:assert/strict');
for(const [q,pol] of [[4,7],[16,19],[64,67]]){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=pol}return z};
 const Q=q*q,V=Array.from({length:Q-1},(_,i)=>i+1);
 const sc=(x,a)=>mul(x>>Math.log2(q),a)*q+mul(x%q,a);
 const det=(x,y)=>mul(x>>Math.log2(q),y%q)^mul(x%q,y>>Math.log2(q));
 let w=2;while(mul(w,w)!==(w^1))w++;
 const F=[0,1,w,w^1], A=Array.from({length:Q},()=>new Set());
 const insert=(x,y)=>{assert.ok(!A[x].has(y));A[x].add(y);A[y].add(x)};
 const remove=(x,y)=>{assert.ok(A[x].delete(y));assert.ok(A[y].delete(x))};
 const rep=x=>Math.min(...F.slice(1).map(c=>sc(x,c)));
 for(const x of V)for(const y of V)if(x<y&&(rep(x)===rep(y)||det(x,y)===1))insert(x,y);
 const patches=new Map();
 for(const x of V)if(rep(x)===x)for(const y of A[x])if(det(x,y)===1){
  const W=[x,y,x^y,sc(x,w)^y,sc(x,w^1)^y].flatMap(z=>F.slice(1).map(c=>sc(z,c)));
  const key=W.slice().sort((a,b)=>a-b).join(',');
  patches.set(key,W);
 }
 assert.equal(patches.size,q*(Q-1)/60);
 const degrees=new Map(), seen=new Set();let M=0,g=0;
 const check=()=>{let m=0;for(const x of V)for(const y of A[x])if(x<y){
   let c=0;for(const z of A[x])if(A[y].has(z))c++;
   assert.ok(c===1||c===2);m++;
 }return m};
 const baseline=check();
 for(const W of patches.values()){
  for(let i=0;i<15;i+=3){const x=rep(W[i]);degrees.set(x,1+(degrees.get(x)||0))}
  if(W.some(x=>seen.has(x)))continue;
  for(const x of W)seen.add(x);
  const gain=1+M%3; M++;g+=gain;
  for(const [i,j] of [[0,1],[0,2],[1,2]])remove(W[i],W[j]);
  for(const [i,j] of [[0,4],[0,7],[1,3],[1,12],[2,5],[2,11]].slice(0,gain+3))insert(W[i],W[j]);
 }
 assert.ok([...degrees.values()].every(d=>d===q/4));
 assert.equal(check(),baseline+g);
 console.log({q,patches:patches.size,M,baseline,g});
}
