#!/usr/bin/env node
'use strict';
const assert = require('node:assert/strict');
const primes = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const guard = 32; // y=8/delta at delta=1/4
const den = primes.reduce((z,p)=>z*BigInt(p),1n);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const centers = new Set();
let mass = 0n;
const seed = new Set([2,7]);
for(let s=0;s<(1<<primes.length);++s){
  let D=1n,V=1n,num=1n,correct=true;
  primes.forEach((p,i)=>{
    if((s>>i)&1){D*=BigInt(p);V*=BigInt(p-1);}
    else num*=BigInt(p-1);
    if(p<=guard && Boolean((s>>i)&1)!==seed.has(p))correct=false;
  });
  const g=gcd(D,V), f=(V/g)+'/'+(D/g);
  assert(!centers.has(f));centers.add(f);
  if(correct){
    mass+=num;
    // Here all suffixes satisfy a more generous deterministic tail cap.
    // [3/4 * (3/7), 3/7] in exact rational arithmetic.
    assert(28n*V>9n*D && 7n*V<=3n*D);
  }
}
assert(!centers.has('3/5'));
let pn=1n,pd=1n;
for(const p of primes.filter(p=>p<=guard)){pn*=BigInt(p-1);pd*=BigInt(p);}
assert(mass*(6n*pd)===den*pn); // phi(2*7)=6
console.log(centers.size,'distinct reduced labels; exact CRT weight and nested interval verified.');
