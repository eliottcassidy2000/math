"use strict";
const assert = require("node:assert/strict");
const mod = (a,p) => (a%p + p)%p;
const qlist=[5,7,11,13,17,19,23,29,31];
const max=224743, bad=new Uint8Array(max+1), P=[];
for(let p=2;p<=max;p++)if(!bad[p]){P.push(p);for(let n=p*p;n<=max;n+=p)bad[n]=1;}
let checks=0;
function good(S,A,B,q){return S.every(([x,k])=>mod(3+A*(x-3)+B*k,q)!==0);}
function verify(S,q){for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  assert.equal(good(S,a,b,q), (a===0||a===1)&&b===0);checks++;
}}
function findCross(q){
 const mp=new Map();
 for(let n=1;n<P.length;n++){
  const x=P[n]%q,k=(n-1)%q;
  if(x===0|| (x===3&&k===0))continue;
  const key=x===3?"3:"+k:x+":*";
  if(!mp.has(key))mp.set(key,[x,k,P[n],n]);
  if(mp.size===2*q-3)return [...mp.values()];
 }
}
for(const q of qlist){
 const S=findCross(q);assert(S);verify(S,q);
 for(let i=0;i<S.length;i++){
   const D=S.filter((_,j)=>j!==i);let noncanonical=false;
   for(let a=0;a<q;a++)for(let b=0;b<q;b++)if((b!==0||a>1)&&good(D,a,b,q))noncanonical=true;
   assert(noncanonical);
 }
 console.log(q,S.length,S.at(-1)[2],S.map(x=>x[2]).join(","));
}
const q=5, pts=[];
for(let x=1;x<q;x++)for(let k=0;k<q;k++)pts.push([x,k]);
let best=Infinity,count=0;
const masks=pts.map(([x,k])=>{let m=0n;for(let a=0;a<q;a++)for(let b=0;b<q;b++)if((b!==0||a>1)&&!good([[x,k]],a,b,q))m|=1n<<BigInt(a*q+b);return m;});
const all=masks.reduce((a,b)=>a|b,0n), cov=new BigUint64Array(1<<pts.length), size=new Uint8Array(cov.length);
for(let m=1;m<cov.length;m++){
 const j=31-Math.clz32(m&-m),prev=m&(m-1);
 cov[m]=cov[prev]|masks[j];size[m]=size[prev]+1;
 if(cov[m]===all){if(size[m]<best){best=size[m];count=0;}if(size[m]===best)count++;}
}
assert.equal(best,7);console.log({checks,exhaustiveSubsets:cov.length,best,minimizers:count});
