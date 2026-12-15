'use strict';
const assert=require('node:assert/strict');
const Q=(m,n)=>3*m**4-16*m**3*n+30*m*m*n*n-32*m*n**3+27*n**4;
for(const [a,b] of [[1,1],[2,-5],[3,-7]]) {
 const s=a*a+b;
 for(let t=0;t<5;t++) assert.equal(Q(a*t+b,t-a),s*s*Q(t,1));
 assert.equal(Q(a,1),s*s*Q(1,0));
}
const mod=(a,m)=>(a%m+m)%m,m=128;
const squares=new Set(Array.from({length:m},(_,i)=>mod(i*i,m)));
let checks=0;
for(let p=3;p<m;p+=8)for(const d of [2,p,2*p]){
 for(let u=0;u<m;u++)for(let v=0;v<m;v++)if((u|v)&1){
  assert(!squares.has(mod(d*u**4-12*p*u*u*v*v+(16*p*p/d)*v**4,m)));
  checks++;
 }
}
assert.equal(-(3**4)+18*9-45,36);
assert.equal(3*Q(2,1),9);
console.log(checks+' primitive residue tests and the three quartic substitutions pass');
