'use strict';
const assert=require('node:assert/strict');
const A=[2,-1,1,0],B=[2,1,1,0],C=[1,2,0,1],I=[1,0,0,1];
const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
const md=(a,p)=>(a%p+p)%p;
function norm(m,p){const z=m.map(x=>md(x,p)),u=z.find(x=>x!==0);let v=1;while(v*u%p!==1)v++;return z.map(x=>x*v%p);}
const key=m=>m.map(a=>a.join('')).join(':');
const next=(m,gens)=>gens.map(g=>[norm(mul(g,m[0]),3),norm(mul(g,m[1]),5)]);
function depth(gens){
 let F=new Map([[key([I,I]),[I,I]]]),sizes=[1],seen=new Map([[key([I,I]),0]]);
 for(let k=1;k<=100;k++){
  const G=new Map();
  for(const m of F.values())for(const v of next(m,gens))G.set(key(v),v);
  sizes.push(G.size);
  const sig=[...G.keys()].sort().join(';'); if(seen.has(sig))return {sizes,start:seen.get(sig),period:k-seen.get(sig)}; seen.set(sig,k);
  F=G;
 }
 throw Error('unsettled');
}
const dims=[depth([A,B,C]),depth([A,C])];
assert.deepEqual(dims.map(o=>[o.start,o.period,o.sizes[o.start]]),[[11,1,1440],[12,3,240]]);
assert.equal(dims[0].sizes[10],1436);
console.log(dims);
const perms=xs=>xs.length?xs.flatMap((x,i)=>perms(xs.filter((_,j)=>j!==i)).map(p=>[x,...p])):[[]];
const mm=(p,q)=>q.map(i=>p[i]);
const parity=p=>p.reduce((n,x,i)=>n+p.slice(i+1).filter(y=>y<x).length,0)%2;
const X=[0,1,2,3,4],S5=perms(X),A5=S5.filter(p=>!parity(p));
const gen=X.map(x=>(x+1)%5); const gp=[X,gen];
while(gp.length<5)gp.push(mm(gen,gp.at(-1)));
const sub=p=>gp.map(g=>{const inv=X.map(x=>p.indexOf(x));return mm(mm(p,g),inv).join('');}).sort().join('|');
const banks=new Set(S5.map(sub));
assert.equal(banks.size,6);
const orb=(G,a)=>new Set(G.map(p=>[p[0],sub(p),a.map(i=>p[i]).sort().join('')].join(';')));
for(const G of [A5,S5]){
const tags=X.flatMap((x,i)=>X.slice(i+1).map(y=>[x,y]));
const seen=new Set(),sizes=[];
for(const a of tags){
 const O=orb(G,a);
 if(seen.has([0,sub(X),a.join('')].join(';')))continue;
 sizes.push(O.size); for(const s of O)seen.add(s);
}
sizes.sort((a,b)=>a-b);assert.deepEqual(sizes,G===A5?[30,30,60,60,60,60]:[60,120,120]);console.log(sizes);assert.equal(seen.size,300);
}

function layers(cap){
 let F=Array.from({length:cap+1},()=>new Map());F[0].set(key([I,I]),[I,I]);
 const sizes=[1];
 for(let d=1;d<=19;d++){
  const G=Array.from({length:cap+1},()=>new Map());
  for(let b=0;b<=cap;b++)for(const m of F[b].values()){
   for(const v of next(m,[A,C]))G[b].set(key(v),v);
   if(b<cap){const [v]=next(m,[B]);G[b+1].set(key(v),v);}
  }
  F=G;sizes.push(new Set(F.flatMap(g=>[...g.keys()])).size);
 }
 return sizes;
}
const L=layers(2);assert.equal(L[10],1431);assert.equal(L[11],1440);assert(L.slice(11).every(x=>x===1440));console.log('two B',L);
for(let n=1n;n<=5n;n++){
 const q=2n**(2n**(n-1n)),k=(q-2n)/2n;
 assert.equal(q*q+1n,2n**(2n**n)+1n);
 assert.equal((q*q-1n)**2n+(2n*q)**2n,(q*q+1n)**2n);
 if(n<=4n){const p=2n**(2n**n)+1n;const nextK=(p-3n)/2n;assert.equal(nextK,2n*(k+1n)**2n-1n);}
}

