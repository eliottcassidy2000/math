'use strict';
const assert=require('node:assert/strict');
const eq=(a,b)=>assert(Math.abs(a-b)<1e-9);
function score(p,l){
 const rho=p.reduce((a,x,i)=>a+x*l[i],0),v=p.map((x,i)=>Math.sqrt(x)*(1-l[i]));
 return p.reduce((a,_,i)=>a+p.reduce((b,_,j)=>b+((i===j?l[i]:0)+v[i]*v[j]/(1-rho))**2,0),0)-1;
}
let c=0;
for(let q=2;q<=12;q++)for(let s=0;s<q;s++)for(const e of [0,.125,.5,.875]){
 const p=Array(q).fill(1/q),l=p.map((_,i)=>i<s?1:i===s?e:0),n=q-s;
 eq(score(p,l),s+(e*(n-1)/(n-e))**2);
 eq(score(p,Array(q).fill((s+e)/q)),(q-1)*((s+e)/q)**2);
 c++;
}
console.log(c+' exact-formula selective and uniform channel fixtures pass');