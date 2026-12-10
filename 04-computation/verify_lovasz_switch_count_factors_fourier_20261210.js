#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const T=(A)=>A[0].map((_,j)=>A.map(r=>r[j]));
const mm=(A,B)=>{const C=T(B);return A.map(r=>C.map(c=>r.reduce((s,x,j)=>s+x*c[j],0)));};
const eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
function inv(A){
 const n=A.length,M=A.map((r,i)=>[...r,...eye(n)[i]]);
 for(let i=0;i<n;i++){
  let j=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][i])>Math.abs(M[j][i]))j=k;
  assert(Math.abs(M[j][i])>1e-12);[M[i],M[j]]=[M[j],M[i]];
  const s=M[i][i];for(let k=0;k<2*n;k++)M[i][k]/=s;
  for(let j=0;j<n;j++)if(j!==i){const a=M[j][i];for(let k=0;k<2*n;k++)M[j][k]-=a*M[i][k];}
 }
 return M.map(r=>r.slice(n));
}
const cx=(x,y=0)=>[x,y], add=([a,b],[c,d])=>[a+c,b+d],
 mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],scale=([a,b],x)=>[a*x,b*x];
function determinant(A){
 const n=A.length;
 if(n===0)return cx(1);
 let d=cx(0);
 for(let j=0;j<n;j++)if(A[0][j][0]||A[0][j][1]){
  const B=A.slice(1).map(r=>r.filter((_,k)=>k!==j));
  d=add(d,scale(mul(A[0][j],determinant(B)),j%2?-1:1));
 }
 return d;
}
function bank(W){
 const n=W.length/2,sites=Array.from({length:n},()=>[]);
 W.forEach((w,i)=>sites[w].push(i));
 const K=sites.map(([a,b],i)=>sites.map(([c,d],j)=>i===j?0:
   a<c&&c<b&&b<d?1:c<a&&a<d&&d<b?-1:0));
 const feasible=[];
 for(let mask=0;mask<1<<n;mask++){
   const next=Array.from({length:2*n},(_,j)=>(j+1)%(2*n));
   for(let i=0;i<n;i++)if(mask>>i&1){const [a,b]=sites[i];[next[a],next[b]]=[next[b],next[a]];}
   let j=0,count=0;do{count++;j=next[j];}while(j!==0);
   if(count===2*n)feasible.push(mask);
 }
 return [K,feasible];
}
const [_,triangle]=bank([0,1,2,0,1,2]);let tri=[0,0,0];
for(const m of triangle)tri[(m&1)+(m>>1&1)]+=m&4?.25:1;
assert.equal(tri.join(','),'1,0.5,1');
let checks=0;
for(const w of [[0,1,2,0,1,2],[0,1,2,3,0,4,1,5,2,4,3,5],[0,1,0,1,2,3,2,3,4,5,4,5]]){
 const [K,sets]=bank(w),n=K.length,x=Array.from({length:n},(_,j)=>(j+1)/2),
     gains=Array.from({length:n},(_,j)=>j*j+1);
 const L=K.map((r,i)=>r.map((k,j)=>k*Math.sqrt(x[i]*x[j]))),E=eye(n),
  O=mm(L.map((r,i)=>r.map((k,j)=>E[i][j]-k)),inv(L.map((r,i)=>r.map((k,j)=>E[i][j]+k))));
 let Z=0;
 const dw=sets.map(m=>{let a=1,g=0;
  for(let j=0;j<n;j++)if(m>>j&1){a*=x[j];g+=gains[j];}
  Z+=a;return [a,g];});
 for(const v of [7,15])for(let h=0;h<v;h++){
  const s=gains.map(g=>Math.sin(Math.PI*h*g/v)),c=gains.map(g=>Math.cos(Math.PI*h*g/v));
  const B=O.map((r,i)=>r.map((u,j)=>c[i]*s[j]*O[j][i]-s[i]*c[j]*u));
  const gram=B.map((r,i)=>r.map((u,j)=>cx(E[i][j],u)));
  let z=cx(0);for(const [a,g] of dw)z=add(z,scale(cx(Math.cos(2*Math.PI*h*g/v),Math.sin(2*Math.PI*h*g/v)),a/Z));
  const lhs=z[0]**2+z[1]**2,[rhs,eps]=determinant(gram);
  const energy=B.reduce((s,r,i)=>s+r.slice(i+1).reduce((a,x)=>a+x*x,0),0);
  assert(Math.abs(lhs-rhs)<1e-10&&Math.abs(eps)<1e-10);
  assert(lhs<=Math.exp(-energy)+1e-10);checks++;
 }
}
console.log(JSON.stringify({directFourierChecks:checks,markedTriangleCoefficients:tri}));
