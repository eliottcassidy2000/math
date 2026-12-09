'use strict';
const a=require('node:assert/strict');
const perm=x=>x.length?x.flatMap((u,i)=>perm(x.filter((_,j)=>i!==j)).map(y=>[u,...y])):[[]];
function census(n){
 const v=Array.from({length:n},(_,i)=>i), ps=perm(v);
 const pairs=v.flatMap(i=>v.slice(i+1).map(j=>[i,j]));
 const free=pairs.filter(([i,j])=>j-i>1);
 const reps=new Map(), raw=new Map();
 for(let b=0;b<2**free.length;b++){
   const S=Object.fromEntries(free.map(([i,j],k)=>[i*n+j,b>>k&1]));
   const f=(i,j)=>i<j?(j===i+1?1:S[i*n+j]):1-f(j,i);
   let lo=Infinity, co=Infinity;
   for(const p of ps){
     const k=pairs.reduce((z,[i,j],k)=>z+(f(p[i],p[j])<<k),0);
     lo=Math.min(lo,k);co=Math.min(co,((1<<pairs.length)-1)^k);
   }
   raw.set(lo,(raw.get(lo)||0)+1);
   const k=Math.min(lo,co);reps.set(k,(reps.get(k)||0)+1);
 }
 const p=[...reps.values()].sort((a,b)=>a-b), q=[...raw.values()].sort((a,b)=>a-b);
 return [q,p,p.reduce((z,k)=>z+k*k,0)];
}
const result=census(5);
console.log(result);
a.equal(result[0].length,12);a.equal(result[1].length,10);a.equal(result[1].reduce((z,k)=>z+k,0),64);
const A=[[0,1,0],[0,0,0],[0,0,0]], B=[[0,0,0],[1,0,0],[0,0,0]], C=[[0,0,1],[0,0,0],[0,0,0]];
const star=(X,Y)=>X.map((r,i)=>r.map((_,j)=>i===j?0:r.reduce((v,x,k)=>v^(x&Y[k][j]),0)));
a.equal(star(star(A,B),C)[0][2],0);
a.equal(star(A,star(B,C))[0][2],1);
// sigma = s/4: 16c = -(s+2)^2-28.
const c16=s=>-((s+2)**2)-28;
for(const s of [-3,-1]){a.equal(c16(s),-29);a.equal(c16(3*s+4),-37)}
// From numerators -7, 5, -1, squared spatial step is 36/16.
for(const [r,s] of [[-7,5],[5,-1],[-1,-7]])a.equal((r*r-29)/4,s);
console.log('Trace transport and nonassociativity: PASS');
