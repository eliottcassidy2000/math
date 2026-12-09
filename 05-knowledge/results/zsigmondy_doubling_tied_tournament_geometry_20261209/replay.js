"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
let checked=0,res=[];
for(let n=2;n<=15;n++){
 const M=2**n-1;
 let u=n, a=0;while(u%2===0){u/=2;a++}
 const B0=2**u-1,B=Array.from({length:a},(_,j)=>2**(2**j*u)+1);
 const expected=B.reduce((s,b)=>s+b-1,0);let forced=0,even=0,period=0;
 for(let x=0;x<M;x++){
  let y=2*x%M,k=1,hit=x!==0&&y===M-x;
  while(y!==x){y=2*y%M;k++;assert(k<=n,'divisor clock');if(x&&y===M-x)hit=true}
  const coords=[B0,...B].map(m=>x%m);
  const h=coords[0]===0&&coords.slice(1).filter(z=>z!==0).length===1;
  assert(hit===h,'Cartesian tied graph');
  if(hit)forced++;if(k%2===0)even++;if(x===1)period=k;checked++;
 }
 assert(forced===expected&&even===M-B0&&period===n,'counts');
 if([6,8,12].includes(n))res.push({n,M,B0,B,translationAndDoubling:M*forced/2,doublingOnly:even/2});
}
console.log(JSON.stringify({checked,res}));