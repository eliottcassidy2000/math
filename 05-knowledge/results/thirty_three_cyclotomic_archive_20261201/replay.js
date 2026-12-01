"use strict";
const assert=require("node:assert/strict");
const mul=(x,y)=>{
 let r=0;while(y){if(y&1)r^=x;y>>=1;x<<=1;if(x&32)x^=37;}return r;
};
function K(x,y){
 const a=x&31,b=x>>5,c=y&31,d=y>>5,z=mul(b,d);
 return (mul(a,c)^z)|((mul(a,d)^mul(b,c)^z)<<5);
}
function pow(x,k,G){let v=1;while(k){if(k&1)v=G(v,x);k>>=1;x=G(x,x);}return v;}
const orbits={}, factors={};
for(let u=1;u<1024;u++)if(pow(u,33,K)===1){
 const o=[1,3,11,33].find(k=>pow(u,k,K)===1);
 const trace=u^pow(u,32,K);assert(trace<32);
 (orbits[o]??=new Set()).add(trace);
 if(trace===0){(factors[o]??=new Set()).add(2);continue;}
 let O=[trace];for(let x=mul(trace,trace);x!==trace;x=mul(x,x))O.push(x);
 let f=[1];for(const x of O){
  const g=Array(f.length+1).fill(0);
  for(let i=0;i<f.length;i++){g[i]^=mul(f[i],x);g[i+1]^=f[i];}f=g;
 }
 assert(f.every(x=>x<=1));
 (factors[o]??=new Set()).add(f.reduce((s,x,i)=>s+(x<<i),0));
}
assert.deepEqual(Object.values(orbits).map(o=>o.size),[1,1,5,10]);
const pows=Array.from({length:10},(_,i)=>2**i%33);
assert.equal(new Set(pows).size,10);assert.equal(pows[5],32);assert.equal(2**10%33,1);
const squares=p=>new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
const sq3=squares(3),sq11=squares(11);
const chi=a=>(sq3.has(a%3)?1:-1)*(sq11.has(a%11)?1:-1);
const positives=Array.from({length:32},(_,i)=>i+1).filter(a=>a%3&&a%11&&chi(a)===1);
assert.deepEqual(positives,[...pows].sort((a,b)=>a-b));
const dyna=[[-12,1],[-3,-2],[-6,1],[-12,-1],[-3,2],[-6,-1]];
for(let i=0;i<6;i++){
 const[a,b]=dyna[i];
 assert.deepEqual([(a*a+33*b*b-213)/12,a*b/6],dyna[(i+1)%6]);
 assert.deepEqual([a,-b],dyna[(i+3)%6]);
}
const roots=[33,31,18,7,9,16];
assert.deepEqual(roots.map((a,i)=>Math.sqrt(a+roots[(i+1)%6])),[8,7,5,4,5,7]);
const cube=[8866128975287528n,-8778405442862239n,-2736111468807040n];
assert.equal(cube.reduce((s,x)=>s+x**3n,0n),33n);
assert.equal(31*55-1672,33);assert.equal(27*55-1463,22);
console.log({degrees:Object.fromEntries(Object.entries(factors).map(([o,S])=>[o,[...S].sort((a,b)=>a-b)])),cycle:dyna,cubicWitness:cube.map(String)});

const poly=Array(31).fill(0);for(let i=0;i<=10;i++)poly[3*i]=1;
const PHI=Array(21).fill(0);
for(let k=30;k>=10;k--){
 const a=poly[k];PHI[k-10]=a;
 for(let j=0;j<=10;j++)poly[k-j]-=a;
}
assert(poly.every(a=>a===0));
const zero=()=>Array(20).fill(0),one=zero();one[0]=1;
function modPoly(a){
 a=[...a];while(a.length<20)a.push(0);
 for(let k=a.length-1;k>=20;k--)if(a[k]){
   const v=a[k];for(let j=0;j<=20;j++)a[k-20+j]-=v*PHI[j];
 }
 return a.slice(0,20);
}
const plus=(a,b)=>a.map((v,i)=>v+b[i]);
const times=(a,b)=>{
 const v=Array(39).fill(0);
 for(let i=0;i<20;i++)for(let j=0;j<20;j++)v[i+j]+=a[i]*b[j];
 return modPoly(v);
};
const z=Array.from({length:33},(_,i)=>modPoly([...Array(i).fill(0),1]));
const eta=positives.map(a=>z[a]).reduce(plus,zero());
const pts=positives.filter(a=>a<33-a);
let P=[one];
for(const a of pts){
 const x=plus(z[a],z[33-a]).map(v=>-v),G=Array.from({length:P.length+1},zero);
 for(let i=0;i<P.length;i++){G[i]=plus(G[i],times(P[i],x));G[i+1]=plus(G[i+1],P[i]);}
 P=G;
}
const k=eta.findIndex((x,i)=>i>0&&x),pairs=P.map(v=>{
 const b=v[k]/eta[k], a=v[0]-b*eta[0];
 assert(v.every((x,i)=>x===a*one[i]+b*eta[i]));
 return [a,b];
});
console.log({cyclotomic:PHI,periodPlus:pairs,periodMinus:pairs.map(([a,b])=>[a+b,-b])});

assert.deepEqual(pairs,[[1,0],[-5,-2],[3,3],[-1,0],[0,-1],[1,0]]);
assert.deepEqual(times(eta,eta),plus(eta,one.map(x=>8*x)));
const bits=e=>pairs.reduce((x,[a,b],i)=>x+(mod2(a+e*b)<<i),0),mod2=x=>(x%2+2)%2;
assert.deepEqual([bits(0),bits(1)],[47,59]);
const T=[48,9,3,5,14,30],D=Array.from({length:64},()=>Array(6).fill(0));
for(let i=0;i<6;i++)D[1<<i][i]=1;
for(let k=1;k<64;k++)for(let i=0;i<6;i++)for(let j=0;j<6;j++)
 if(!(k>>j&1)&&(T[i]>>j&1))D[k|1<<j][j]+=D[k][i];
assert.equal(D[63].reduce((a,b)=>a+b,0),33);
