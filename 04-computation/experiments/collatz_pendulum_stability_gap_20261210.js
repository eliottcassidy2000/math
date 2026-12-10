// Exact integer replay for the first gap of the positive one-type clock board.
"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
let cases=0,cycles=0,signings=0, transversals=0;
function examine(x){
 const n=x.length,g=x.slice(1).map((v,i)=>v-x[i]);
 const d=Math.min(...g.slice(2).map((v,i)=>v*g[i]));
 let c=x[0]*x[1]+x[n-2]*x[n-1];
 for(let i=0;i<n-2;i++)c+=x[i]*x[i+2];
 const best=[c,c-2*x[0]*x[1]],one=[new Set(),new Set()];
 let other=[Infinity,Infinity];
 function perm(p,rem){
  if(rem.length){
   for(const i of rem)perm([...p,i],rem.filter(j=>j!==i));
   return;
  }
  if(p[1]>p[n-1])return;
  cycles++;
  const e=p.map((i,j)=>x[i]*x[p[(j+1)%n]]), s=e.reduce((a,b)=>a+b,0);
  if(p.some((a,i)=>Math.abs(a-p[(i+1)%n])>=3)){
   other[0]=Math.min(other[0],best[0]-s);
   other[1]=Math.min(other[1],best[1]-s+2*Math.min(...e));
  }
  for(let m=0;m<(1<<n);m++){
   let val=s,q=0;
   e.forEach((v,j)=>{if((m>>>j)&1){val-=2*v;q^=1;}});
   one[q].add(val);signings++;
  }
 }
 perm([0],x.slice(1).map((_,i)=>i+1));
 for(let q=0;q<2;q++){
  const vals=[...one[q]].sort((a,b)=>b-a);
  const predicted=Math.min(d,2*x[0]*(q?x[2]-x[1]:x[2]+x[1]));
  assert(vals[0]===best[q],"best");
  assert(vals[0]-vals[1]===predicted,"second gap");
 }
 assert(other[0]===d,"unfrustrated order gap");
 assert(other[1]>=Math.min(d,2*x[0]*(x[2]-x[1])),"frustrated order gap");
 cases++;
}
let z=7365;
for(let n=3;n<=8;n++)for(let t=0;t<9;t++){
 let u=0;const x=[];
 for(let j=0;j<n;j++){z=(Math.imul(z,1664525)+1013904223)>>>0;u+=1+(z%20);x.push(u);}
 examine(x);
}
function canon(p){const i=p.indexOf(0);p=[...p.slice(i),...p.slice(0,i)];
 return [p.join(""),[0,...p.slice(1).reverse()].join("")].sort()[0];
}
for(let n=4;n<=8;n++){
 for(let k=0;k<n**6;k++){
  let j=k,p=[];for(let i=0;i<6;i++){p.push(j%n);j=Math.floor(j/n);}
  if(new Set(p).size!==n)continue;
  let sig=null,coherent=true;
  function choices(s){if(s.length===n){
    const c=canon(s.slice().sort((a,b)=>a-b).map(i=>p[i]));
    if(sig===null)sig=c;else if(c!==sig)coherent=false;return;
  }p.forEach((v,i)=>{if(v===s.length)choices([...s,i]);});}
  choices([]);
  const blocks=p.filter((x,i)=>x!==p[(i+1)%p.length]);
  assert(coherent===(blocks.length===n),"coherent transversal iff blocks");
  transversals++;
 }
}
console.log(JSON.stringify({cases,cycles,signings,transversals}));
