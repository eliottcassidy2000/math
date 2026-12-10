#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const divisors=n=>Array.from({length:n},(_,i)=>i+1).filter(k=>n%k===0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(a,m)=>(a%m+m)%m;
function primePowers(n){
 const out=[];
 for(let p=2;p<=n;p++)if(n%p===0){
  let q=1;while(n%p===0){n/=p;q*=p;}
  out.push({p,q});
 }
 return out;
}
function divide(f,g) {
 let r=f.slice(), d=g.length-1, h=Array(Math.max(0,r.length-d)).fill(0n);
 for(let i=r.length-1;i>=d;i--){
  const a=r[i];if(a!==0n){h[i-d]=a;for(let j=0;j<=d;j++)r[i-d+j]-=a*g[j];}
 }
 return [h,r.slice(0,d)];
}
const phi=[null];
for(let n=1;n<=72;n++){
 let f=Array(n+1).fill(0n);f[0]=-1n;f[n]=1n;
 for(const d of divisors(n))if(d<n){
  let r;[f,r]=divide(f,phi[d]);assert(r.every(x=>x===0n));
 }
 phi.push(f);
}
function missing(f,ds){
 let z=0;
 for(let i=0;i<ds.length;i++){
  const d=ds[i], r=Array(d).fill(0n);
  for(let j=0;j<f.length;j++)r[j%d]+=f[j];
  if(divide(r,phi[d])[1].some(x=>x!==0n))z|=1<<i;
 }
 return z;
}
// Relax to arbitrary collections of binary edge packets; direct OR closure.
let strings=0;
const special={};
for(let m=2;m<=15;m++){
 const ds=divisors(m).slice(1), supports=new Set();
 for(let mask=0;mask<1<<m;mask++){
  supports.add(missing(Array.from({length:m},(_,j)=>BigInt((mask>>j)&1)),ds));strings++;
 }
 const merged=new Set([0]);
 for(const s of supports)for(const t of [...merged])merged.add(s|t);
 let min=Infinity;
 for(const s of merged){
  let d=1,deg=0;for(let j=0;j<ds.length;j++)if((s>>j)&1){d=lcm(d,ds[j]);deg+=phi[ds[j]].length-1;}
  if(d===m)min=Math.min(min,deg);
 }
 assert.equal(min,primePowers(m).reduce((z,{q})=>z+phi[q].length-1,0));
 special[m]=m-1-min;
}
function build(m){
 const pp=primePowers(m), s=pp.length, A=5+2*s,B=2*A+1;
 const a=Array.from({length:B},(_,i)=>i).find(i=>(A*i-1)%B===0),b=(1-A*a)/B;
 const edge=new Map(), signed=new Map();
 let x=0,y=0;
 function point(w,z){
  const h=B*x-A*y, j=mod(a*x+b*y,m);
  if(!w.has(h))w.set(h,Array(m).fill(0n));
  w.get(h)[j]+=z;
  if(w===edge)assert.equal(w.get(h)[j],1n);
 }
 function U(n){point(signed,1n);for(let i=0;i<n;i++){point(edge,1n);x++;}point(signed,-1n);}
 function V(n){y+=n;}
 for(let k=0;k<m;k++){
  U(4);V(1);
  for(const {p,q} of pp){
   const hot=k%q<q/p;
   U(1);V(hot?2:1);U(1);V(hot?1:2);
  }
  U(1);V(B-1-3*s);
 }
 assert.equal(x,m*A);assert.equal(y,m*B);
 const ds=divisors(m).slice(1);
 const e=[...edge.values()].reduce((a,f)=>a|missing(f,ds),0);
 const w=[...signed.values()].reduce((a,f)=>a|missing(f,ds),0);
 assert.equal(e,w);
 const d=ds.filter((q,i)=>((e>>i)&1)!==0);
 assert.equal(d.join(','),pp.map(x=>x.q).sort((a,b)=>a-b).join(','));
 return m-1-d.reduce((z,q)=>z+phi[q].length-1,0);
}
const ex={};for(let m=2;m<=72;m++){const a=build(m);if(m<=15)assert.equal(a,special[m]);if([6,12,18,30,36,60,72].includes(m))ex[m]=a;}
console.log(JSON.stringify({binaryStrings:strings,words:71,optimalCommonDegrees:ex}));
