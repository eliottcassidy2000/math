'use strict';
const a=require('node:assert/strict');
const mod=(x,m)=>(x%m+m)%m;
for(let r=1;r<=4;r++){
 const m=2**r,seen=new Map();
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let k=0;k<m;k++)for(let l=0;l<m;l++){
  // 1,I,J,JI coordinates. In the other basis I and J swap, and JI changes sign.
  const key=[i+j,k-l,k+l,i-j,i+k,j+l,j-l,i-k].map(x=>mod(x,m)).join(',');
  if(seen.has(key)){a.equal(mod(i-seen.get(key),m),m/2);}else seen.set(key,i);
 }
 a.equal(seen.size,m**4/2);
}
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{const d=g(a,b);return [a/d,b/d]};
const plus=(u,v)=>F(u[0]*v[1]+v[0]*u[1],u[1]*v[1]);
function logTrunc(n){
 let e=0,m=1;while(m*2<=n){m*=2;e++}
 function part(an,bn){let a=BigInt(an),b=BigInt(bn),ap=a,bp=b,z=F(0n);for(let k=0;k<n;k++){z=plus(z,F(2n*ap,bp*BigInt(2*k+1)));ap*=a*a;bp*=b*b;}return z;}
 const x=part(1,3),y=part(n-m,n+m);return plus(F(BigInt(e)*x[0],x[1]),y);
}
const P=[0,0],L=[0,0];let sum=0n;
for(let m=2;m<=96;m++){
 const l=logTrunc(m),v=2n**BigInt(m)*l[1]/l[0];sum=2n*sum+v;
 L[m]=Number(sum/2n**BigInt(m));let p=true;for(let k=2;k*k<=m;k++)if(m%k===0)p=false;P[m]=P[m-1]+(+p);
}
const D=n=>P[n]-L[n], M=n=>D(2*n)-2*D(n);
for(let n=2;n<=12;n++)for(let k=1;n*2**k<=96;k++){
 const z=Array.from({length:k},(_,j)=>2**(k-j-1)*M(n*2**j)).reduce((s,t)=>s+t,0);
 a.equal(2**k*D(n),D(n*2**k)-z);
}
console.log('One exact trace bit per modulus, rational baseline, finite dyadic inversion: PASS');
