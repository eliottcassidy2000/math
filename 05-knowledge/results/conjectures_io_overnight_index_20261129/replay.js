#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
for(const [P,ps,M,exps] of [
 [4000000000000n,[2,3,5,7,11,13,17,19,23,29],42n,[344n,332n]],
 [1000000n,[2,3,5,7,11,13],20n,[79n,78n]],
]){
 const W=ps.reduce((a,p)=>a*BigInt(p),1n),H=ps.reduce((a,p)=>a*BigInt(p-1),1n);
 const n=H*(P+W),d=W*P*P;
 for(const [j,delta] of [0n,10n].entries()){
  let a=1n,b=1n,l=0;
  for(let i=0n;i<M;i++){
   const u=(624n-delta)*M-1000n*i;
   if(u<=0n)break;
   a*=n*1000n*M;b*=d*u;++l;
  }
  assert(a*10n**exps[j]<b);
  console.log('cutoff '+P+', threshold '+delta+'/1000: '+l+' factors, bound <10^(-'+exps[j]+')');
 }
}
