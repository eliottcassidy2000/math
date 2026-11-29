'use strict';
const assert=require('node:assert/strict'), F=x=>(x*x*x-x)/6n;
const mod=(x,m)=>(x%m+m)%m;
const H=(t,g)=>5n*F(t)+52n*t+g-49n*(g+1n)/2n;
function A(t,g,w){
 return [[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]]
 .map(([a,b,c])=>t+(-g+7n*a+7n*b+w*c)/2n).concat(t+2n*g);
}
const sum=(A,k)=>A.reduce((s,x)=>s+x**k,0n);
const height=A=>A.reduce((s,x)=>s+F(x),0n);
for(const t of [10n,50n,6450n,1000000n])for(const g of [-1n,1n]){
 const a=A(t,g,-1n),b=A(t,g,1n);
 assert(a.concat(b).every(x=>x>=2n));
 assert(sum(a,1n)===sum(b,1n)&&sum(a,2n)===sum(b,2n));
 assert(height(a)===H(t,g)&&height(b)===H(t,g)+49n);
}
assert.equal(H(10n,1n),1297n);
assert.deepEqual([9n,25n,49n].map(p=>H(10n,1n)%p),[1n,22n,23n]);
assert.deepEqual([9n,25n,49n].map(p=>H(6450n,1n)%p),[1n,2n,2n]);
// Test all target residues for a representative higher power of each prime.
for(const [p,mult,e] of [[2n,2n,7n],[3n,3n,4n],[5n,1n,3n],[7n,1n,3n]]){
 const m=p**e,sets=[];
 for(const g of [1n,-1n]){
  const s=new Set();for(let t=0n;t<m*mult;t++){if(p===2n&&t%2n)continue;s.add(mod(H(t,g),m));}
  sets.push(s);
 }
 assert.equal(new Set([...sets[0],...sets[1]]).size,Number(m));
 if(p!==7n)assert(sets.every(s=>s.size===Number(m)));
}
console.log('Paired moments, phase witnesses, and higher-power residue checks passed.');

const n=H(70126n,1n);
assert.equal(n,287379616888379n);
assert.deepEqual([n%9n,n%25n,n%49n],[2n,4n,8n]);
