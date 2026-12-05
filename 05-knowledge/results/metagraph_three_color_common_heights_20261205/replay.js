// node replay.js
const assert=require('node:assert/strict');

function edges(n){const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e}
function table(n,mask,ee=edges(n)){
 const o=new Uint32Array(n),m=1<<n;for(let k=0;k<ee.length;k++){const [i,j]=ee[k];if(mask>>k&1)o[j]|=1<<i;else o[i]|=1<<j}
 const E=new Uint32Array(m*n),F=new Uint32Array(m*n),H=new Uint32Array(m);H[0]=1;
 for(let i=0;i<n;i++){E[(1<<i)*n+i]=1;F[(1<<i)*n+i]=1}
 for(let u=1;u<m;u++)for(let i=0;i<n;i++)if(u>>i&1){
 const e=E[u*n+i],f=F[u*n+i];H[u]+=e;
 for(let j=0;j<n;j++)if(!(u>>j&1)){let k=(u|1<<j)*n+j;if(o[i]>>j&1) E[k]+=e;else F[k]+=f}
 }
 return {E,F,H}
}

function canon(n,m,ee=edges(n)){
 const A=Array.from({length:n},()=>Array(n).fill(0));let deg=Array(n).fill(0);
 for(let j=0;j<ee.length;j++){let [x,y]=ee[j];if(m>>j&1)[x,y]=[y,x];A[x][y]=1;deg[x]++}
 const bags=Array.from({length:n},()=>[]);deg.forEach((v,i)=>bags[v].push(i));let mn=Infinity;
 function all(i,o){if(i===n){let c=0;ee.forEach(([x,y],j)=>{if(A[o[y]][o[x]])c|=1<<j});mn=Math.min(mn,c);return}
  for(const x of bags[i])if(!o.includes(x))all(i,[...o,x]);
  if(!bags[i].some(x=>!o.includes(x)))all(i+1,o)
 }all(0,[]);return mn;
}
function census(n){
 const E=edges(n),F=E.flatMap(([a,b],j)=>[b-a>1?j:-1]).filter(x=>x>=0);
 let d=new Map();
 for(let t=0;t<1<<F.length;t++){
  let m=0,p=true;const rem=E.map(([a,b])=>E.findIndex(([c,d])=>c===n-1-b&&d===n-1-a));
  for(let j=0;j<F.length;j++)if(t>>j&1)m|=1<<F[j];
  for(let j of F)if(!!(m>>j&1)!==!!(m>>rem[j]&1))p=false;
  const can=canon(n,m,E);
  let c=d.get(can);
  if(!c){let s=true;for(let k=1;k<n;k++)if(!E.some(([a,b],j)=>a<k&&b>=k&&(m>>j&1)))s=false;
   c={can,m,t,shape:[],s,h:table(n,m,E).H.at(-1),til:0,blue:0};d.set(can,c);
  }
  c.til++;if(p)c.blue++;
 }
 return [...d.values()];
}
const all=Object.fromEntries([4,5,6,7].map(n=>[n,census(n)]));
assert.deepEqual([4,5,6,7].map(n=>all[n].length),[4,12,56,456]);
for(const [n,m,h,t,b] of [[5,8,9,9,1],[5,10,9,9,3],[5,40,15,5,1],[5,76,15,3,3],[7,174,27,27,3],[6,18,15,15,0]]){
 const x=all[n].find(s=>s.can===canon(n,m));assert(x.s);
 assert.deepEqual([x.h,x.til,x.blue],[h,t,b]);
}
assert(!all[5].some(x=>x.h===15&&x.blue===0));
assert(!all[6].some(x=>x.h===9&&x.blue>0&&x.blue<x.til));
console.log('Certified the seed colors, the equal-height switch contrast, and the small exclusions.');
