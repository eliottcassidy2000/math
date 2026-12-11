'use strict';
const assert=require('node:assert/strict');
const sum=a=>a.reduce((x,y)=>x+y,0n);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,p)=>(x%p+p)%p;
function line(a,t){
 const u=2n*a*a-1n;
 const v=[u+a,u-a,-u,-u-1n,1n],b=[1n-4n*a,3n-4n*a,4n*a-3n,4n*a-1n,-1n];
 return v.map((x,i)=>t*x+b[i]);
}
function Q(r){return (sum(r.map(x=>x*x))-1n)/2n;}
assert.equal(Q(line(2n,2n)),154n);
let n=0;
for(let a=2n;a<=120n;a++)for(let t=-10n;t<=10n;t++){
 const r=line(a,t);
 assert.equal(sum(r),-1n);assert.equal(sum(r.map(x=>x**3n)),-1n);
 n++;
}
const L0=32n*121n*3n*7n*19n*23n*47n,L=7n*L0;
assert.equal(gcd(89n,2n*L),1n);
function T(x){return (x**3n-x)/6n;}
for(let i=1n;i<=25n;i++){
 const r=line(2n+i*L,2n+(i+23n)*L),q=Q(r);
 assert.equal(mod(q,L),154n);
 const d=110n+i*L,m=2n*(q-d)+1n;
 assert.equal(mod(m,2n*L),89n);assert.equal(new Set(r).size,5);
 assert.equal(sum(r.map(x=>T(m+x))),5n*T(m)+m*d);
}
console.log(n+' exact Segre-line checks and 25 same-gate tetrahedral identities');
