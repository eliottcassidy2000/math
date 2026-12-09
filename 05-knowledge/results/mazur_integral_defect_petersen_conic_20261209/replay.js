"use strict";
const ok=(b,s)=>{if(!b)throw Error(s);};
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push([a,b]);
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(V[i].every(a=>!V[j].includes(a)))E.push([i,j]);
const mod=x=>(x%5+5)%5;
const dot=(a,b)=>mod(a.reduce((s,v,i)=>s+v*b[i],0));
const key=x=>[1,2,3,4].map(k=>x.map(v=>mod(k*v)).join("")).sort()[0];
const axes=new Map();
for(let i=0;i<125;i++){
 const x=[0,i%5,Math.floor(i/5)%5,Math.floor(i/25)%5,0];x[4]=mod(-x.reduce((a,b)=>a+b,0));
 if(x.every(v=>!v)||dot(x,x))continue;
 ok(new Set(x).size===5,"isotropic line labels all five sites");
 const f=V.map(([a,b])=>mod(x[a]+x[b]));
 const m=E.map(([a,b],i)=>f[a]===f[b]?i:-1).filter(i=>i>=0);
 ok(m.length===5&&new Set(m.flatMap(i=>E[i])).size===10,"perfect matching");
 axes.set(key(x),m);
}
ok(axes.size===6,"conic size");
const ms=[...axes.values()];
for(let i=0;i<ms.length;i++)for(let j=0;j<i;j++)ok(ms[i].filter(e=>ms[j].includes(e)).length===1,"meeting");
const A=Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>BigInt(i===j?3:E.some(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))?-1:0)));
let prev=1n;
for(let k=0;k<8;k++){
 for(let i=k+1;i<9;i++)for(let j=k+1;j<9;j++)A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/prev;
 prev=A[k][k];
}
ok(A[8][8]===2000n,"spanning trees");
function banana(es){
 const W=es.reduce((a,b)=>a*b,1);return es.reduce((s,v)=>s+W/v,0);
}
ok(banana([2,3])===5&&banana([1,2,3])===11&&banana([1,1,1,1,1,1,1,3])===22,"modular graph examples");
ok(5*5+5===5**3-5**2-10*5-20&&(3*5**2-2*5-10)%11===0,"order-five point singular at 11");
console.log({axes:ms,determinant:String(A[8][8]),modularGraphOrders:[5,11,22]});