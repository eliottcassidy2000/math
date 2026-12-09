'use strict';
const assert=require('node:assert/strict');
const V=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,k)=>[i,i+1+k])).flat();
const E=V.flatMap((t,i)=>V.map((s,j)=>i<j&&t.every(k=>!s.includes(k))?[i,j]:null).filter(Boolean));
const idx=(i,j)=>E.findIndex(([a,b])=>i===a&&j===b||i===b&&j===a);
const F=[];function go(P){if(P.length===5){if(idx(P[4],P[0])>=0&&P[1]<P[4])F.push(P);return;}
for(let j=P[0]+1;j<10;j++)if(!P.includes(j)&&idx(P.at(-1),j)>=0)go([...P,j]);}
for(let i=0;i<10;i++)go([i]);
const faces=[0,3,5,7,9,10].map(i=>F[i]);
const edges=p=>p.map((v,i)=>idx(v,p[(i+1)%5]));
for(let i=0;i<15;i++)assert.equal(faces.filter(p=>edges(p).includes(i)).length,2);
for(let v=0;v<10;v++)assert.equal(new Set(faces.filter(p=>p.includes(v)).map(p=>{
 const j=p.indexOf(v); return [p[(j+4)%5],p[(j+1)%5]].sort().join(':');
})).size,3);
assert.equal(F.length,12);
for(const p of F)assert.equal(edges(p).filter(i=>154>>i&1).length%2,+!faces.includes(p));
console.log('Petersen face incidence, surface links and residual holonomy: PASS');
