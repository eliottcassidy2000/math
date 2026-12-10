#!/usr/bin/env node
'use strict';
// Finite checks of the prime-class projection and hitting construction.
// These do not test GRH, the asymptotic analytic bound, or rational solubility.
const assert = require('node:assert/strict');
const primes=[];
for(let n=2;n<=4000;n++) if(primes.every(p=>p*p>n||n%p))primes.push(n);
const chi = (a,p) => {
  a=((a%p)+p)%p;
  if(!a)return 0;
  let b=a,e=(p-1)/2,t=1;
  while(e){if(e%2)t=t*b%p;b=b*b%p;e=Math.floor(e/2);}
  return t===1?1:-1;
};
const sf = a => {
  let n=-a,d=-1;
  for(const p of primes){
    if(p*p>n) break;
    let e=0;while(n%p===0){n/=p;e^=1;}
    if(e)d*=p;
  }
  return d*n;
};
const etas=[p=>1,p=>p%4===1?1:-1,p=>[1,7].includes(p%8)?1:-1,p=>[1,3].includes(p%8)?1:-1];
const ds=Array.from({length:250},(_,i)=>-7-8*i);
let tests=0, deletions=0;
const rows=[];
for(const b of [1,3,5,7]){
  const ps=primes.filter(p=>p%8===b);
  const hits=new Map(ps.map(p=>[p,new Set()]));
  for(const D of ds){
    const d=sf(D);
    assert.equal((d%8+8)%8,1);
    for(const p of primes.filter(p=>p>2)){
      if(D%p===0 && d%p!==0)deletions++;
      const directly=Number(p%8===b&&chi(D,p)===-1);
      const projected=D%p===0?0:etas.reduce((s,f)=>s+f(b)*f(p)*(1-chi(d,p)),0)/8;
      assert.equal(projected,directly);
      if(directly)hits.get(p).add(D);
      tests++;
    }
  }
  const remaining=new Set(ds), bank=[];
  while(remaining.size){
    let k=0,best=0;
    for(const p of ps){
      const c=[...hits.get(p)].filter(d=>remaining.has(d)).length;
      if(c>k){best=p;k=c;}
    }
    assert(k>0);
    bank.push(best);
    for(const d of hits.get(best))remaining.delete(d);
  }
  assert(ds.every(d=>bank.some(p=>chi(d,p)===-1)));
  const H=bank.reduce((a,p)=>a*BigInt(p),1n), s=1n+8n*H, crt=2n-s*s;
  assert.equal((crt%8n+8n)%8n,1n);
  for(const p of bank)assert.equal((crt%BigInt(p)+BigInt(p))%BigInt(p),1n);
  rows.push({b,bank});
}
assert(deletions>0);
console.log(JSON.stringify({tests,deletions,rows}));
