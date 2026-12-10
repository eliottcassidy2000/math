#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(a,p)=>(a%p+p)%p;
function pellMul([a,b],[c,d],p){return [mod(a*c+2n*b*d,p),mod(a*d+b*c,p)];}
function pell(k,p){
  let a=[1n,0n], b=[3n,2n];
  for(;k;k>>=1n){if(k&1n)a=pellMul(a,b,p);b=pellMul(b,b,p);}
  return a;
}
function crt(row) {
  let j=0n,M=1n;
  for(const p of row){
    let t=0n;
    while(mod(3n*(j+M*t)**2n+2n,p))t++;
    assert(t<p);j+=M*t;M*=p;
  }
  return [j,M];
}
const out=[];
for(const ell of [5,7,11,13,17]){
  const row=[];
  for(let p=24*ell+1;row.length<4;p+=24*ell)if(isPrime(p))row.push(BigInt(p));
  const [j,M]=crt(row);
  const local=row.map(p=>p-1n);
  const K=local.reduce(lcm,1n), prod=local.reduce((a,b)=>a*b,1n);
  assert(K*BigInt(ell)**3n<=prod);
  assert((3n*j*j+2n)%M===0n);
  for(const p of row)assert.equal(pell(K,p).join(','),'1,0');
  out.push({ell,j:String(j),modulus:String(M),loss:String(prod/K)});
}
// Small full-modulus checks of the inherited quadratic norm lift.
for(const j of [2n,3n,4n,5n]){
  const s=1n,w=4n*s*(3n*j*j+2n);
  let K=1n;while(pell(K,4n*w).join(',')!=='1,0')K++;
  const B=8n*s*s*j*(j*j+6n), modulus=16n*w*w;
  const [P,Q]=pell(K,modulus);
  assert((P-1n)%modulus===0n);
  assert((B*P+4n*w*s*Q-B)%(8n*w*w)===0n);
  assert((B*Q+2n*w*s*P-2n*w*s)%(4n*w)===0n);
}
console.log(JSON.stringify(out));
