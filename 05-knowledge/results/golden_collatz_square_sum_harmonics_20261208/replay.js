'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(v,m)=>(v%m+m)%m;
const hf=(v,m)=>mod(v*((m+1)/2),m);
function order(a,m){let x=mod(a,m),j=1;while(x!==1){x=mod(a*x,m);j++;}return j;}
for(let x=0;x<19;x++){
  let e=x,o=x;for(let j=0;j<6;j++){e=hf(e,19);o=hf(3*o+1,19);if(j===2)assert.equal(o,x);}
  assert.equal(e,mod(11*x,19));assert.equal(o,x);
}
assert.equal(order(2,19),18);
assert.equal(gcd(2**6-1,3**6-1),7);assert.equal(gcd(2**18-1,3**18-1),133);
assert.equal(2**3%19,8);assert.equal(2**8%19,9);
for(let r=0;r<5;r++){const m=19*5**(r+1);assert.equal(order(2**12%m,m),3*5**r);}
const m=19*31;
assert.equal(order(2**6%m,m),15);
const xs=[8];for(let j=0;j<15;j++)xs.push(mod((j%2?0:9)-xs.at(-1),16));
assert.equal(new Set(xs).size,16);assert.equal(xs[14],9);assert.equal(xs[15],0);
for(let j=1;j<15;j++)assert([9,16,25].includes(xs[j]+xs[j-1]));
const b=Array(8).fill(0);for(const x of xs.slice(0,15))b[x%8]++;
assert.deepEqual(b,[1,2,2,2,2,2,2,2]);
console.log(xs.join(' → '), b, 'all checks passed');
