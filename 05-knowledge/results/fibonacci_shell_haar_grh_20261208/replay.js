"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},F=[1,2],R=n=>Array.from({length:n},(_,i)=>i);
while(F.at(-1)<700)F.push(F.at(-1)+F.at(-2));
const f=(a,b)=>[(3*a+4*b)/5,(4*a-3*b)/5];
const sq=f(5,3);ck(Math.abs(sq[0]**2+sq[1]**2-34)<1e-9,"3-4-5 Haar");
for(let k=1;k<F.length;k++){
 const N=F[k],e=R(N).map(j=>(j*j+7*j+11)%19-8),P=[0];
 for(const x of e)P.push(P.at(-1)+x);
 const S=(lo,n)=>P[lo+n]-P[lo];
 function rec(lo,k,t){
  const m=F[k];
  if(!t||t===m||k===0)return 0;
  const a=F[k-1],b=k===1?1:F[k-2];
  const D=(b*S(lo,a)-a*S(lo+a,b))/m;
  return t<=a?(t/a)*D+rec(lo,k-1,t):(1-(t-a)/b)*D+rec(lo+a,Math.max(k-2,0),t-a);
 }
 for(let t=0;t<=N;t++)ck(Math.abs(rec(0,k,t)+t/N*S(0,N)-P[t])<1e-8,"positive spine");
 function energy(lo,k){
  if(k===0)return 0;
  const m=F[k],a=F[k-1],b=k===1?1:F[k-2],d=S(lo,a)*b-S(lo+a,b)*a;
  return d*d/(a*b*m)+energy(lo,k-1)+energy(lo+a,Math.max(0,k-2));
 }
 ck(Math.abs(energy(0,k)+S(0,N)**2/N-e.reduce((s,x)=>s+x*x,0))<1e-6,"orthogonality");
}
const odd=(n,sign)=>{let a=3*n+sign;while(a%2===0)a/=2;return a;};
const cycles=[[1],[5,7],[17,25,37,55,41,61,91]];
for(const C of cycles)ck(C.every((x,i)=>odd(x,-1)===C[(i+1)%C.length]&&odd(-x,1)===-C[(i+1)%C.length]),"signed copies");
ck(2+7-(5+3)===1&&(2-5)**2+(7-3)**2===25,"additive pair geometry");
console.log({largestTree:F.at(-1),signedCopies:cycles.length*2,additiveGap:1,markedDisplacement:[-3,4],euclideanLength:5,arithmeticHaarWidths:[9,16,25]});
