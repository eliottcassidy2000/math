// Run: node EXACT-WEDGE-CLASS.js
'use strict';
const assert=require('node:assert/strict');
function squarefree(n){for(let q=2;q*q<=n;q++)if(n%(q*q)===0)return false;return true;}
function primes(n){const a=[];for(let p=3;p<=n;p+=2)if(!a.some(q=>p%q===0))a.push(p);return a;}
function mod(a,m){return (a%m+m)%m;}
let pairs=0, tested=0;
for(const p of primes(149)){
 let D=p*p;
 while(D<=5*p*p&&!(D%4===1&&D%p===p-1&&squarefree(D)))D++;
 assert(D<=5*p*p);
 let m=Infinity;
 // Anything outside this box has norm above p².
 for(let a=-p;a<=p;a++)for(let b=-1;b<=1;b++){
   if((a||b)&&mod(a+b,p)===0)m=Math.min(m,a*a+D*b*b);
   tested++;
 }
 assert.equal(m,p*p);
 pairs++;
}
let degreeChecks=0;
for(let D=5;D<=20000;D+=12)if(squarefree(D)){
 let r=1,m=3;
 while(m<D){
   const a=Math.floor(Math.sqrt(m));
   // b≠0 would give norm at least D; b=0 at square norms fails
   // membership in (3,sqrt(-D)-1)^k, whose reduction modulus is 3^k.
   if(a*a===m)assert.notEqual(a%m,0);
   assert.equal(mod(r*r+D,m),0);
   const t=[0,1,2].find(t=>mod((r+t*m)**2+D,3*m)===0);
   assert.notEqual(t,undefined);
   r+=t*m; m*=3; degreeChecks++;
 }
}
// Explicit pair q=(3,sqrt(-29)-1), q^6=(x), N(x)=3^6.
let r=1,m=3;
while(m<729){
 const t=[0,1,2].find(t=>mod((r+t*m)**2+29,3*m)===0);
 r+=t*m;m*=3;
}
const b=[5,-5].find(b=>mod(2+b*r,729)===0);
assert.notEqual(b,undefined);
assert.equal(4+29*b*b,729);
console.log({sharpFamilies:pairs, exactNormCandidates:tested, lowDegreeNonPrincipalChecks:degreeChecks, explicitContact:[29,3,6,2,b]});
