#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(a,q)=>(a%q+q)%q;
function generated(q,vecs){
 let a=new Set([0]);
 for(const [x,y] of vecs){
  const b=new Set();
  for(const i of a)for(let j=0;j<q;j++)
    b.add(mod(Math.floor(i/q)+j*x,q)*q+mod(i%q+j*y,q));
  a=b;
 }
 return a.size;
}
function minors(q,vecs){
 const l=[[q,0],[0,q],...vecs];let a=0;
 for(let i=0;i<l.length;i++)for(let j=0;j<i;j++)
   a=gcd(a,l[i][0]*l[j][1]-l[i][1]*l[j][0]);
 return q*q/a;
}
let checks=0;
for(const p of [2,3,5])for(let r=1;r<=3;r++){
 if(p===5&&r===3)continue;
 const q=p**r;
 for(let k=0;k<=r+1;k++){
   const v=[[-1,1],[-1+p**k,1]];
   assert.equal(generated(q,v),p**(2*r-Math.min(r,k)));
   assert.equal(generated(q,v),minors(q,v));checks++;
 }
 for(let e=0;e<=r;e++)for(let f=0;f<=r;f++)for(const b of [0,1,p,p+1]){
   const v=[[p**(r-e),b*p**(r-e)],[(b+1)*p**(r-f),p**(r-f)]];
   assert.equal(generated(q,v),minors(q,v));checks++;
 }
}
function binom(n,k){
 let c=1n;for(let j=1n;j<=k;j++)c=c*(n-j+1n)/j;
 return c;
}
let jets=0;
for(const p of [2n,3n,5n,7n])for(let m=-28n;m<=28n;m++){
 if(m===0n)continue;
 let k=1n,t=m;while(t%p===0n){t/=p;k*=p;}
 for(let j=1n;j<k;j++)assert(binom(m,j)%p===0n);
 assert(binom(m,k)%p!==0n);jets++;
}
console.log(JSON.stringify({latticeChecks:checks,jetChecks:jets}));
