#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
function vp(x,p,r){if(x===0)return r;let j=0;while(x%p===0){x/=p;j++;}return j;}
let comparisons=0;
for(const p of [2,3,5,7])for(let r=1;r<=3;r++){
 const q=p**r;
 for(let j=1;j<=r;j++)for(let c=0;c<q;c++){
   const t=Math.max(j,r-vp(c,p,r)), d=p**(r-t+j), got=new Set();
   for(let u=1;u<q;u++)if(u%p!==0&&((u-1)*p**(r-j))%q===0)got.add(((u-1)*c)%q);
   for(let delta=0;delta<q;delta++){
     assert.equal(got.has(delta),delta%d===0);comparisons++;
   }
 }
}
function pow(a,b,m){let z=1;for(;b;b>>=1){if(b&1)z=z*a%m;a=a*a%m;}return z;}
assert.equal(pow(7,9,27),1);assert(pow(7,3,27)!==1);
assert.equal(pow(19,2,7),4);
assert.equal(pow(3,12,37),10);assert.equal(pow(7,12,37),10);
assert.equal(18%9,0);assert(18%27!==0);
assert.equal(36%9,0);assert(36%27!==0);
console.log(JSON.stringify({comparisons,conductor19SharedDepth:1,conductors27and7SharedDepth:0,auxiliaryPrimes:[7,37]}));
