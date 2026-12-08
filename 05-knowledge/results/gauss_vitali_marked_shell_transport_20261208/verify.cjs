'use strict';
const a=require('node:assert/strict');
const primes=[5,13,17],M=5*13*17;
const reps=Array(6001).fill(0);
for(let x=-77;x<=77;x++)for(let y=-77;y<=77;y++)if(x*x+y*y>0&&x*x+y*y<=6000)reps[x*x+y*y]++;
const pref=[0];for(let n=1;n<=6000;n++)pref[n]=pref[n-1]+reps[n];
function filter(x,i=0){
 if(i===primes.length)return pref[Math.floor(x)];
 const p=primes[i];return filter(x,i+1)-2*filter(x/p,i+1)+filter(x/(p*p),i+1);
}
let s=0;
for(let n=1;n<=6000;n++){
 if(primes.every(p=>n%p))s+=reps[n];
 a.equal(filter(n),s);
 if(primes.every(p=>n%p))a.equal(reps[n]<Math.PI,reps[n]===0);
}
a.equal(reps[M],32);
a.equal(reps[2*M],32);
a.equal(reps[3*M],0);
for(const n of [37,38])a.equal(primes.every(p=>n%p),true);
a.equal(reps[37],8);a.equal(reps[38],0);
const co=primes.reduce((x,p)=>x*(1-1/p),1);
a.equal(reps[1]>Math.PI*co,true);
console.log('Checked the exact finite-bank filter, the virtual 1105 boxes and sharp spacing examples.');
