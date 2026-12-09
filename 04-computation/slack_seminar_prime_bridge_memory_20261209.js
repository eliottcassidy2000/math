'use strict';
const assert=require('node:assert/strict');
const N=2e6,skip=new Uint8Array(N+1),all=[],labels=[1,3,7,9];
for(let p=2;p*p<=N;p++)if(!skip[p])for(let q=p*p;q<=N;q+=p)skip[q]=1;
for(let p=7;p<=N;p++)if(!skip[p])all.push([p,labels.indexOf(p%10)]);
function report(lo,hi){
 const w=all.filter(([p])=>p>=lo&&p<=hi).map(x=>x[1]),n=w.length,A=[];
 for(let i=0;i<n;i++)if(w[i]===1||w[i]===2)A.push(i);
 const T=[0,0,0,0];
 for(let i=0;i<A.length;i++){const j=A[i],k=A[(i+1)%A.length];if(w[j]===w[k])continue;
  let m=0;for(let v=(j+1)%n;v!==k;v=(v+1)%n)m|=w[v]===0?1:2;
  T[m]+=w[j]===2?1:-1;
 }
 function fit(k){
  const size=4**k,C=Array.from({length:size},()=>[0,0,0,0]);
  for(let i=0;i<n;i++){let x=0;for(let j=k-1;j>=0;j--)x=4*x+w[(i+n-j)%n];C[x][w[(i+1)%n]]++}
  const cnt=C.map(r=>r.reduce((a,b)=>a+b,0)),P=C.map((r,i)=>r.map(v=>v/(cnt[i]||1)));
  function bridge(S,a,b){
   let h=Array(size).fill(0),max=Math.max(...P.map((r,i)=>S.includes(i%4)?S.reduce((q,z)=>q+r[z],0):0));assert(n*max**120<1e-9);
   for(let t=0;t<120;t++)h=h.map((_,i)=>S.includes(i%4)?P[i][b]+S.reduce((q,z)=>q+P[i][z]*h[(4*i+z)%size],0):0);
   return P.reduce((q,row,i)=>i%4===a?q+cnt[i]*S.reduce((p,z)=>p+row[z]*h[(4*i+z)%size],0):q,0)
  }
  const V=S=>bridge(S,2,1)-bridge(S,1,2),x=V([0]),y=V([3]),z=V([0,3]);assert(Math.abs(z+T[0])<1e-7);return[x,y,z-x-y]
 }
 return {n,T,f1:fit(1),f2:fit(2),f3:fit(3)};
}
const train=report(7,1e6),test=report(1e6+1,2e6),abs=fit=>fit.reduce((s,v,i)=>s+Math.abs(v*test.n/train.n-test.T[i+1]),0);
console.log(JSON.stringify({full:report(7,2e6),train,test,heldOutErrors:[abs(train.f1),abs(train.f2)]},null,2));
