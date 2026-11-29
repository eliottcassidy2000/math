'use strict';
const assert=require('node:assert/strict');
const cyclo=[0n];
for(let d=1;d<101;d++){
 let a=(1n<<BigInt(d))-1n;
 for(let j=1;j<d;j++)if(d%j===0){assert(a%cyclo[j]===0n);a/=cyclo[j];}
 cyclo.push(a);
}
function LL(d){
 for(let j=2;j*j<=d;j++) assert(d%j);
 const m=(1n<<BigInt(d))-1n;
 let s=4n;
 for(let i=0;i<d-2;i++)s=(s*s-2n)%m;
 assert(s===0n);
}
function isqrt(n){
 let a=0n,b=n+1n;
 while(b-a>1n){const q=(a+b)/2n;if(q*q<=n)a=q;else b=q;}
 return a;
}
for(const [P,F,removed,mersenne,ps,exps] of [
 [4000000000000n,101,{97:[11447]},[89],[2,3,5,7,11,13,17,19,23,29],[816n,803n]],
 [1000000n,67,{41:[13367],43:[431],47:[2351],53:[6361,69431],59:[179951]},[61],[2,3,5,7,11,13],[255n,254n]],
]){
 for(let d=1;d<F;d++){
  const q=BigInt(d);
  let b=cyclo[d];
  if(b<=P*P)continue;
  if(mersenne.includes(d)){assert(b===(1n<<q)-1n);LL(d);continue;}
  for(const x of (removed[d]||[]).map(BigInt)){assert(x<P&&b%x===0n);b/=x;}
  for(let a=b%q||q;a*P*P<b;a+=q){
   if(b%a!==0n)continue;
   const v=b/a,s=isqrt(v);
   assert(s*s!==v || s<=P);
  }
 }
 const W=ps.reduce((a,p)=>a*BigInt(p),1n),H=ps.reduce((a,p)=>a*BigInt(p-1),1n);
 const num=H*(P+W),den=W*P*P,f=BigInt(F);
 for(const [j,delta] of [0n,4200n].entries()){
  let a=1n,b=1n,l=0;
  for(let i=0n;;i++){
   const u=(263080n-delta)*f-420000n*i;
   if(u<=0n)break;
   a*=num*420000n*f;b*=den*u;++l;
  }
  assert(a*10n**exps[j]<b);
  console.log(String(P),F,l,'< 10^-'+exps[j]);
 }
}
const ord=m=>{let x=2%m,d=1;while(x!==1){x=(2*x)%m;++d;}return d;};
assert.deepEqual([3,5,7,13,1093,3511].map(p=>ord(p*p)),[6,20,21,156,364,1755]);
