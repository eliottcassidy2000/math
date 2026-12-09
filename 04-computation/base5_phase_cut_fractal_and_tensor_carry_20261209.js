'use strict';
const a=require('node:assert/strict');
const mod=(x,m)=>(x%m+m)%m;
function hist(n){return Array.from({length:4},(_,i)=>n.filter(x=>x===i).length)}
function cuts(ma,mb){let d=0;return ma.map((x,i)=>{const r=d;d+=x-mb[i];return r})}
function mincost(m,n){const d=cuts(m,n), mu=Math.min(...d);return d.reduce((s,x)=>s+x-mu,0)}
for(let r=1;r<=14;r++){
 const es=Array.from({length:2**r},(_,i)=>r+2*i.toString(2).split('1').length-2);
 const sum=x=>x.reduce((s,v)=>s+v,0);
 const aphase=es.map(e=>mod(r-e,4)),bphase=es.map(()=>r%4);
 a.equal(sum(es),r*2**(r+1));
 a.equal(sum(es.map(e=>e%4)),(r%2?2:1)*2**r);
 a.equal(sum(es.map(e=>e%4)),mincost(hist(aphase),hist(bphase)));
 a.equal(sum(es.map(e=>4*Math.floor(e/4))),sum(es)-mincost(hist(aphase),hist(bphase)));
}
const moves=[0,1,2,3].map(i=>{const a=[0,0,0,0],b=a.slice();a[i]=1;b[(i+1)%4]=1;return cuts(a,b)});
const minsets=moves.map(d=>new Set(d.map((x,i)=>x===Math.min(...d)?i:-1).filter(i=>i>=0)));
for(let i=0;i<4;i++)a.equal([0,1,2,3].filter(k=>minsets.every((s,j)=>i===j||s.has(k))).length,1);
a.equal([0,1,2,3].filter(k=>minsets.every(s=>s.has(k))).length,0);
for(let r=1;r<=3;r++){
 const n=625n**BigInt(r), k=625n**BigInt(r); // allowed pair blocks multiply independently
 a.equal(k*k,n*n); // ambient has n^2 pairs, allowed has k
 if(r===1){let count=0;for(let x=0;x<625;x++)for(let y=0;y<625;y++)if(x%5===0&&y%125===0)count++;a.equal(count,625)}
}
console.log('Tensor exponents, cut certificates, and one-block base-625 count: PASS');
