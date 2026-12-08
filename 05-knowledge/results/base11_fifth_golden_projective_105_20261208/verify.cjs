'use strict';
const a=require('node:assert/strict');
const mod=(x,p)=>((x%p)+p)%p, D=x=>x**5-5*x**3+5*x;
const I=[1,0,0,1],U=[1,-13,1,3],F=[0,-3,1,-1],T=[-7,5,-1];
const inv=(a,p)=>{for(let j=1;j<p;j++)if(mod(j*a,p)===1)return j;throw Error('not a unit')};
const m=(x,y,p)=>[x[0]*y[0]+x[1]*y[2],x[0]*y[1]+x[1]*y[3],x[2]*y[0]+x[3]*y[2],x[2]*y[1]+x[3]*y[3]].map(z=>mod(z,p));
const canon=(x,p)=>{const z=x.map(a=>mod(a,p)),c=inv(z.find(Boolean),p);return z.map(a=>a*c%p)};
const eq=(x,y)=>x.join(',')===y.join(',');
const ord=(x,p,pr=false)=>{let y=I,j=0;do{y=m(y,x,p);j++}while(!eq(pr?canon(y,p):y,I));return j};
function group(p) {
 const q=[I],seen=new Set([I.join(',')]);
 for(let i=0;i<q.length;i++)for(const b of [F,U]){
  const v=canon(m(q[i],b,p),p),k=v.join(',');
  if(!seen.has(k)){q.push(v);seen.add(k)}
 }
 return q.length;
}
a.deepEqual([5,7,11].map(group),[24,336,660]);
a.deepEqual([5,7,11].map(p=>ord(F,p,true)),[4,8,11]);
a.equal(ord(F,11),55);a.equal(ord(F,7),48);
for(const [i,x] of T.entries()){a.equal((x*x-29)/4,T[(i+1)%3]);a.equal((x-13)/(x+3),T[(i+1)%3]);}
for(let p of [3,5,7,11])a.equal(ord(U,p,true),3);
for(let x=-50;x<=50;x++)a.equal(mod(D(x)-x**5,30),0);
a.deepEqual(T.map(x=>[mod(x**5,11),mod(D(x),11)]),[[1,9],[1,6],[10,10]]);
a.deepEqual(T.map(x=>[mod(x**5,105),mod(D(x),105)]),[[98,98],[80,5],[104,104]]);
const fixed=f=>Array.from({length:105},(_,i)=>i).filter(i=>mod(f(i),105)===i).length;
a.equal(fixed(D),75);a.equal(fixed(x=>x**5),45);
function P(x){return mod(mod(D(x),105)**5,105)}
a.equal(Array.from({length:105},(_,x)=>x).every(x=>P(P(P(P(x))))===x),true);
a.equal(P(P(2))===2,false);
console.log('Verified the signed Möbius rotation, the 105 gate, and the prime-local projective clocks.');
