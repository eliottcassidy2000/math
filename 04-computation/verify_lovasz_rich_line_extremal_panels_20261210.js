#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const mod=(a,q)=>(a%q+q)%q;
function run(q,n,cap){
 const d=n+1, points=[], data=new Map();
 const normalize=v=>{
   const a=v.find(x=>x!==0);if(a===undefined)return -1;
   let b=1;while(a*b%q!==1)b++;
   return v.reduce((z,x)=>z*q+(x*b)%q,0);
 };
 for(let i=1;i<q**d;i++){
   let j=i,v=Array(d);for(let a=d-1;a>=0;a--){v[a]=j%q;j=Math.floor(j/q);}
   if(v.find(x=>x!==0)===1){points.push(i);data.set(i,v);}
 }
 const emit=(u,v,k)=>normalize(data.get(u).map((x,i)=>mod(x+k*data.get(v)[i],q)));
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)%q;
 const hyper=points.map(i=>points.filter(j=>dot(data.get(i),data.get(j))===0));
 const keys=new Set();let checked=0,planesChecked=0;
 for(let i=0;i<points.length;i++)for(let j=i+1;j<points.length;j++){
   if((i*points.length+j)% (cap>0?cap:1)!==0)continue;
   const H1=new Set(hyper[i]),H2=new Set(hyper[j]);
   const A=hyper[i].filter(x=>!H2.has(x)), B=hyper[j].filter(x=>!H1.has(x));
   assert.equal(A.length,q**(n-1));assert.equal(B.length,A.length);
   const S=new Set([...A,...B]);const key=[...S].sort((a,b)=>a-b).join(',');
   assert(!keys.has(key));keys.add(key);checked++;
   for(const a of A)for(const b of B)for(let k=1;k<q;k++)assert(!S.has(emit(a,b,k)));
   const a=A[0],b=B[0],line=new Set([a,b,...Array.from({length:q-1},(_,i)=>emit(a,b,i+1))]);
   const seen=new Set(line);let deficiency=0, signedDiff=0;
   const Ar=new Set(A.filter((_,i)=>i===0||i%11!==2)), Br=new Set(B.filter((_,j)=>j===0||j%7!==3));
   for(const w of points)if(!seen.has(w)){
     const P=new Set(line);
     for(let x=0;x<q;x++)for(let y=0;y<q;y++)P.add(normalize(data.get(w).map((v,k)=>mod(v+x*data.get(a)[k]+y*data.get(b)[k],q))));
     assert.equal(P.size,q*q+q+1);
     for(const v of P)seen.add(v);
     const r1=[...P].filter(v=>A.includes(v)).length,r2=[...P].filter(v=>B.includes(v)).length;
     assert.equal(r1,q);assert.equal(r2,q);
     const z1=[...P].filter(v=>Ar.has(v)).length,z2=[...P].filter(v=>Br.has(v)).length;
     deficiency+=2*q-z1-z2;signedDiff+=z1-z2;planesChecked++;
   }
   assert.equal(seen.size,points.length);
   assert.equal(deficiency,2*q**(n-1)-Ar.size-Br.size);
   assert.equal(signedDiff,Ar.size-Br.size);
 }
 if(!cap)assert.equal(checked,points.length*(points.length-1)/2);
 return {q,n,checked,planesChecked};
}
console.log(JSON.stringify([run(3,3,0),run(3,4,47),run(5,3,53)]));
