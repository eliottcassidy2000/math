'use strict';
const assert=require('node:assert/strict');
const range=n=>Array.from({length:n},(_,i)=>i);
const pairs=xs=>xs.flatMap((x,i)=>xs.slice(i+1).map(y=>[x,y]));
const ps=pairs(range(5));
const A=ps.map(u=>ps.map(v=>+(u.every(x=>!v.includes(x)))));
assert.equal(A.flat().reduce((a,b)=>a+b)/2,15);
for(const i of range(5)){
 const x=range(5).map(j=>5*+(i===j)-1);
 const F=ps.map(([a,b])=>x[a]+x[b]);
 for(const u of range(10))assert.equal(A[u].reduce((s,z,v)=>s+z*F[v],0),-2*F[u]);
}
for(const [a,b] of ps){
 const R=range(5).filter(x=>x!==a&&x!==b);
 const L=R.map(i=>ps.findIndex(x=>x.includes(a)&&x.includes(i)));
 const M=R.map(i=>ps.findIndex(x=>x.includes(b)&&x.includes(i)));
 for(const i of range(3))for(const j of range(3)){
  const s=ps.findIndex(x=>x.every(z=>R.includes(z)&&z!==R[i]));
  if(i===j)assert(A[L[i]][s]&&A[s][M[j]]&&!A[L[i]][M[j]]);
  else assert(A[L[i]][M[j]]);
 }
}
const mod=(a,p)=>(a%p+p)%p;
const mul=(a,b,p)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]].map(z=>mod(z,p));
assert.deepEqual(mul(mul([1,-2,0,1],[1,-2,0,1],5),[2,-1,1,0],5),[3,4,1,0]);
const frieze=t=>{const a=[0,1];for(let j=1;j<6;j++)a.push(t*a[j]-a[j-1]);return a;};
const paths=a=>{let count=0;function dfs(s,u){if(s===31){count++;return;}for(const v of range(5))if(!(s>>v&1)&&(u<0||(u<v?a[v-u]>0:a[u-v]<0)))dfs(s|(1<<v),v);}dfs(0,-1);return count;};
const phi=(1+Math.sqrt(5))/2;
assert.deepEqual([paths(frieze(phi)),paths(frieze(-1/phi))],[1,11]);
for(const p of [3,5,7,11,19,29,31,41,59,61,71,79,101]){
 const traces=range(p).filter(t=>mod(t*t-t-1,p)===0);
 assert.equal(traces.length,p===5?1:([1,4].includes(p%5)?2:0));
 for(const t of traces){
  const mt=[t,p-1,1,0];
  let q=[1,0,0,1];for(let n=0;n<5;n++)q=mul(q,mt,p);
  assert.deepEqual(q,[p-1,0,0,p-1]);
  const inv=x=>range(p).find(y=>mod(x*y,p)===1);
  const F=x=>x===p?t:x===0?p:mod(t-inv(x),p);
  const fixed=range(p+1).filter(x=>F(x)===x);
  assert.equal(fixed.length,p===5?1:(p%5===1?2:0));
 }
}
console.log('Petersen contrast, all square charts, sign paths and prime frieze tests verified');
