#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const tau=(v,g)=>Math.max(0,...v,Math.ceil(v.reduce((a,b)=>a+b,0)/g));
const u=(a,j,h)=>Math.max(0,Math.min(a,j)-Math.max(0,a-h));
const bound=(as,g,d)=>{
 const a=as[0],out=[];
 for(let j=1;j<=a;j++){
  const direct=tau(as.map(x=>Math.min(j,x)),g);
  out.push(Math.min(direct,...Array.from({length:d+1},(_,h)=>d-h+tau(as.map(x=>u(x,j,h)),g))));
 }
 return out;
};
let checks=0;
for(let a=1;a<=40;a++)for(let b=1;b<=a;b++)for(let j=0;j<=a;j++){
 for(let h=0;h<=a+2;h++){
  assert.equal(u(b,j,h),Math.max(0,Math.min(b,h)-Math.max(0,b-j)));
  checks++;
 }
 assert.equal(u(b,j,a-j),Math.min(j,b,a-b,a-j));
}
const profile=bound([4,3,3,2,1],2,4);
assert.equal(JSON.stringify(profile),'[3,4,4,4]');
const near=bound([20,20,19],2,20);
assert(Math.max(...near.map((v,j)=>v-j-1))===1);
const equal=bound([20,20,20],2,23);
assert(Math.max(...equal.map((v,j)=>v-j-1))===3);
console.log(JSON.stringify({checks,profile,nearDefect:1,homocyclicDefect:3}));
