'use strict';
const assert=require('node:assert/strict');
function count(k,poly){function m(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a>>k)a^=poly;}return r;}
 const A=Array.from({length:1<<k},(_,i)=>i),w=A.find(x=>x>1&&(m(x,x)^x^1)===0);
 assert(w);const hist=new Map();for(const y of A){const t=m(y,y)^m(w,y);hist.set(t,(hist.get(t)||0)+1);}
 return 1+A.reduce((s,x)=>s+(hist.get(m(m(x,x),x)^1)||0),0);
}
assert.deepEqual([[2,7],[4,19],[6,67],[8,283]].map(([k,p])=>count(k,p)),[7,21,49,273]);
function multD(D,a,n){const s=new Set();for(const d of D)s.add(a*d%n);return [...s].sort((u,v)=>u-v).join();}
let all=Array.from({length:1024},(_,m)=>Array.from({length:10},(_,i)=>(m>>i&1)?i+1:20-i));
function orbits(a){const seen=new Set(),hist={};for(let D of all){const key=multD(D,1,21);if(seen.has(key))continue;let s=key,l=0;do{seen.add(s);s=multD(s.split(',').map(Number),a,21);l++;}while(s!==key);
 hist[l]=(hist[l]||0)+1;}return hist;}
assert.deepEqual(orbits(17),{2:8,6:168});assert.deepEqual(orbits(4),{1:16,3:336});
assert.equal(all.filter(D=>multD(D,8,21)===multD(D,20,21)).length,0);
const odd=x=>(12*x+11)%21;
assert.equal(new Set(Array.from({length:21},(_,i)=>odd(i))).size,7);
for(let x=0;x<21;x++)assert.equal(odd(x)%3,2);
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let r=1n;r<=24n;r++)if(r%3n){const q=2n**r,n=q*q+q+1n,alpha=r%3n===1n?q*q:q;
assert.equal((2n*alpha)**r%n,1n);assert.equal(alpha**3n%n,1n);
assert([1n,3n].includes(gcd(n,q*q-1n)));}
console.log('Frobenius point counts, cyclic torsion tests, 21-address orbits, and the Collatz collapse verified.');
