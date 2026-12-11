'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,n)=>((a%n)+n)%n;
function min2(d,u){
 let best=d*d;
 for(let y=1;y<=d/2&&y*y<best;y++){
  const r=mod(u*y,d);
  best=Math.min(best,y*y+Math.min(r,d-r)**2);
 }
 return best;
}
for(let s=2;s<=40;s++){
 const m=s*s,d=m*m+1;
 assert.equal(gcd(s,d),1);
 assert.equal(min2(d,1),2);
 assert.equal(min2(d,m),d);
 assert.equal(mod(1+m*m,d),0);
}
console.log('39 exact lattice pairs: equal area, minima squared 2 and d');
