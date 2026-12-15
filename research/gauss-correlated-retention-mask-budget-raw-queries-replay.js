'use strict';
const assert=require('node:assert/strict');
const c2=n=>n*(n-1)/2;
const info=(s,n,h)=>c2(s)+(n?s*h*h/n:0)+(n>1?c2(h)**2/c2(n):0);
let c=0;
for(let s=0;s<12;s++)for(let n=3;n<20;n++)for(let h=1;h<n;h++){
 const a=h/n, got=a*info(s+1,n-1,h-1)+(1-a)*info(s,n-1,h)-info(s,n,h);
 const want=a*(1-a)*n/(n-1)*(s+(h-1)**2/(n-2));
 assert(Math.abs(got-want)<1e-10);c++;
}
const z=info(0,6,3),b=.5*(info(1,5,2)+info(0,5,3)),one=.4;
[1/25,3/50,11/150,13/150].forEach((v,i)=>assert(Math.abs(v-[z,b,b+one/2,b+one][i]/15)<1e-12));
console.log(c+' increment formulas and four six-position budgets pass');