#!/usr/bin/env node
'use strict';
// Numeric orientation for the analytic scale; not an asymptotic certificate.
const assert=require('node:assert/strict');
const A=3, kappa=2;
function ints(ell,l){
 const b=Math.min(ell-1,60), N=12000,h=b/N;
 let z=0,m=0;
 for(let i=0;i<=N;i++){
   const x=i*h,w=i===0||i===N?1:i%2?4:2;
   const a=w*Math.exp(-l*x)/(1-x/ell);
   z+=a;m+=x*a;
 }
 return [z*h/3,m*h/3];
}
function run(ell){
 let lo=.8,hi=1.3;
 for(let i=0;i<40;i++){const m=(lo+hi)/2,[z,s]=ints(ell,m);if(s>z)lo=m;else hi=m;}
 const l=(lo+hi)/2,[cb]=ints(ell,l);
 let corr=0, term=1;
 const floor=ell*Math.exp(-A*ell);
 for(let k=1;k<=40;k++){term*=l/k;corr+=term*(1-floor**k)/k;}
 const rhoTimesL=(Math.exp((1-l)*ell)*ell)*(A*ell-Math.log(ell)+corr)/cb;
 return {ell,lambda:l,scaledRho:rhoTimesL/ell**2,scaledRate:kappa*Math.E/A*rhoTimesL/ell**2};
}
const rows=[20,40,80,160,320].map(run);
assert(Math.abs(rows.at(-1).scaledRate-kappa)<.03);
assert(Math.abs(rows.at(-1).scaledRate-kappa)<Math.abs(rows[0].scaledRate-kappa));
console.log(JSON.stringify(rows));
