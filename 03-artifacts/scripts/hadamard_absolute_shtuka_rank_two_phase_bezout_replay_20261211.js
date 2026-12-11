'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,m)=>((a%m)+m)%m;
const f=([a,b,c,e],u)=>b+(a-e)*u-c*u*u;
function phases(bank,d){
 return Array.from({length:d},(_,u)=>u).filter(u=>gcd(u,d)===1&&bank.every(A=>mod(f(A,u),d)===0));
}
const A=[2,1,1,1], S=[1,5,0,1], R=[1,1,1,2];
assert.deepEqual(phases([A,S],5),[3]);
for(let d=2;d<100;d++)if(d!==5)assert.deepEqual(phases([A,S],d),[]);
for(let d=2;d<100;d++)assert.deepEqual(phases([A,R],d),[]);
for(let u=3;u<=40;u++){
 const d=u*u-u-1;
 assert(phases([A],d).includes(u));
}
console.log('golden phase exact at 5, opposed chart no phase, and 38 unbounded single-chart examples');
