'use strict';
const assert=require('node:assert/strict');
const mod=(x,m)=>((x%m)+m)%m;
const chi=p=>[0,1,-1,-1,1][p%5];
function eu(n){
 let r=1;
 for(let p=2;p*p<=n;p++)if(n%p===0){
  let a=0;while(n%p===0){n/=p;a++;}
  if(chi(p)<0 || p===5&&a>1)return 0;
  if(chi(p)>0)r*=2;
 }
 if(n>1){if(chi(n)<0)return 0;if(chi(n)>0)r*=2;}
 return r;
}
let sum=0,support=0;
for(let n=1;n<=1600;n++){
 let z=0;for(let u=0;u<n;u++)z+=+(mod(u*u-u-1,n)===0);
 assert.equal(z,eu(n));sum+=z;support+=+(z>0);
}
console.log('1600 direct counts: '+sum+' marked phases on '+support+' supported levels');
