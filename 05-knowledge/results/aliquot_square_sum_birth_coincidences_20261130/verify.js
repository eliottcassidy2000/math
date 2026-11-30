'use strict';
const A=require("node:assert/strict");
const N=4095, ss=new Int32Array(N+1);
for(let d=1;d<=N/2;d++) for(let n=d*2;n<=N;n+=d)ss[n]+=d;
function neighbors(n) {
  const x=[];for(let k=Math.floor(Math.sqrt(n))+1;k*k<2*n;k++)x.push(k*k-n);
  return x;
}
function rails(n) {
  let e=0;for(let k=2;k*k<2*n;k++){
    const S=k*k; e+=Math.max(0,Math.floor((S-1)/2)-Math.max(1,S-n)+1);
  }
  return e;
}
const E=new Int32Array(N+1), hits=[];
for(let n=1;n<=N;n++){
 E[n]=E[n-1]+neighbors(n).length;
 A.equal(E[n],rails(n));
 if(E[n]===ss[n])hits.push([n,E[n]]);
}
A.deepEqual(hits,[[1,0],[3,1],[20,22],[30,42]]);
A.deepEqual(neighbors(20),[5,16]); A.deepEqual(neighbors(30),[6,19]);
A.equal(E[19],20);A.equal(E[29],40);
A.equal(20+ss[20],ss[30]);A.equal(ss[38],ss[20]);
A.equal(ss[26]+26,ss[30]);A.equal(ss[41]+41,ss[30]);
// Rational part of the analytic cutoff: 64*(63/64)^3/7 > 42/5.
A(5*63**3>42*7*64**2);
const sigs=n=>{
 const G=Array.from({length:n+1},()=>[]);
 for(let v=1;v<=n;v++)for(const u of neighbors(v)){
   const t=1<<(Math.sqrt(u+v)-2);G[v].push([u,t]);G[u].push([v,t]);
 }
 const paths=Array(n+1).fill(-1), R=new Set([0]);
 for(let v=1;v<=n;v++)if(paths[v]<0){
   paths[v]=0;const stack=[v];
   while(stack.length){const u=stack.pop();for(const [j,t] of G[u]){
     if(paths[j]<0){paths[j]=paths[u]^t;stack.push(j);}
     else for(const r of [...R])R.add(r^paths[j]^paths[u]^t);
   }}
 }
 return [...R].sort((a,b)=>a-b);
};
const W19=sigs(19), W20=sigs(20);
A.equal(W19.length,4);A.equal(W20.length,8);
const cycle=[5,11,14,2,7,9,16,20];
const x=cycle.reduce((s,u,i)=>{
 const k=Math.sqrt(u+cycle[(i+1)%cycle.length]);A(Number.isInteger(k));return s^(1<<(k-2));
},0);
A.equal(x,30);A(W20.includes(x)&&!W19.includes(x));
A.deepEqual(sigs(29),sigs(30));
const triangles=[];
for(let i=1;i<=32;i++)for(let j=i+1;j<=32;j++)for(let k=j+1;k<=32;k++)
 if([i+j,j+k,k+i].every(x=>Number.isInteger(Math.sqrt(x))))triangles.push([i,j,k]);
A.deepEqual(triangles,[[6,19,30]]);
console.log({finiteCutoff:N,hits,birth20:neighbors(20),birth30:neighbors(30),signatureDimensions:[2,3,5,5]});
