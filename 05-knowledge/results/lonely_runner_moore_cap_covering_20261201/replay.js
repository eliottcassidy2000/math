"use strict";
const assert=require("node:assert/strict");
const n=50, mod=(x,m)=>(m+x%m)%m;
function edge(a,b){
 if(a===b)return false;if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5),j=Math.floor(b%25/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return mod(y-x-i*j,5)===0;
 return i===j&&(a<25?[1,4]:[2,3]).includes(mod(y-x,5));
}
const N=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>edge(i,j)));
const U=[],cnt=new Uint8Array(n);let caps=0,extensions=0;
function pc(k){let i=0;while(k){k&=k-1;i++;}return i;}
function check(){
 const M=N.flatMap((_,x)=>cnt[x]===2?[x]:[]),R=N.flatMap((_,x)=>cnt[x]===0&&!U.includes(x)?[x]:[]);
 const labels=M.map(x=>U.reduce((s,u,i)=>edge(u,x)?s|1<<i:s,0));
 const rows=[...M,...R].map(p=>M.flatMap((x,i)=>p===x||edge(p,x)?[labels[i]]:[]));
 const counts=Array(256).fill(0);
 for(const r of rows)for(let j=0;j<r.length;j++)counts[r.reduce((s,k,i)=>i===j?s:s|k,0)]++;
 for(let S=0;S<256;S++)if(pc(S)===6)assert.equal(counts[S],6);
 for(let S=0;S<256;S++)if(pc(S)===5){
  let beta=0;
  for(let i=0;i<M.length;i++)if((labels[i]&S)===labels[i])
   for(let j=i+1;j<M.length;j++)if((labels[j]&S)===labels[j]&&edge(M[i],M[j]))beta++;
  let z=0;for(let j=0;j<8;j++)if(!(S>>j&1))z+=counts[S|1<<j];
  assert.equal(z,15+beta);assert.equal(beta,3);extensions++;
 }
 caps++;
}
function dfs(start){
 if(U.length===8){check();return;}
 for(let i=start;i<n;i++)if(cnt[i]===0&&N[i].every(j=>cnt[j]<2)){
  U.push(i);for(const j of N[i])cnt[j]++;
  dfs(i+1);U.pop();for(const j of N[i])cnt[j]--;
 }
}
dfs(0);assert.equal(caps,750);assert.equal(extensions,42000);
const C=(n,k)=>{let q=1;for(let i=1;i<=k;i++)q=q*(n+1-i)/i;return q;};
assert.equal(C(58,6)-3192*C(29,3),28811790);
assert.equal(C(54,2)-(336+25*6),945);
assert.equal(53-(15+5),33);
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let a=0;a<55;a++)for(let t=1;t<55;t++)if(gcd(t,55)===1){
 const S=Array.from({length:28},(_,j)=>mod(a+j*t,55));
 const b=mod(2*S.reduce((a,b)=>a+b,0),55);
 assert.equal(b,mod(a+41*t,55));assert(!S.includes(b));
}
const counts=new Set;
function match(P,S){
 if(!P.length){if(new Set(S).size===3)counts.add([...S].sort().join(","));return;}
 const a=P[0];
 for(let j=1;j<P.length;j++){
  const b=P[j],k=a===5?b:b===5?a:mod(3*(a+b),5);
  match(P.filter((_,i)=>i!==0&&i!==j),[...S,k]);
 }
}
match([0,1,2,3,4,5],[]);
assert.equal(counts.size,10);
console.log({HoffmanSingletonCaps:caps,fiveCenterChecks:extensions,safeExtensionsAtDegree57:33,cyclicProgressions:"all unit steps rejected"});
