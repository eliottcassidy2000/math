"use strict";
const f=[-8,31,-37,-27,1];
const N=2_000_000,A=new Uint8Array(N+1),ps=[];
for(let i=2;i<=N;i++)if(!A[i]){ps.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)A[j]=1;}
function power(e,p){
 const mod=x=>(x%p+p)%p;
 function mul(a,b){
  const r=Array(7).fill(0);
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)r[i+j]=mod(r[i+j]+a[i]*b[j]);
  for(let i=6;i>=4;i--)for(let j=0;j<4;j++)r[i-4+j]=mod(r[i-4+j]-r[i]*f[j]);
  return r.slice(0,4);
 }
 let a=[0,1,0,0],b=[1,0,0,0];
 for(;e;a=mul(a,a),e=Math.floor(e/2))if(e%2)b=mul(b,a);
 return b;
}
const out=[];
for(const m of [1,2,3,4,5,8,16]){
 const p=ps.find(p=>p>2&&(p-1)%m===0&&power((p-1)/m,p).join(",")==="1,0,0,0");
 if(p)out.push({m,p,commonPeriodBound:(p-1)/m});
}
console.log(JSON.stringify(out));
