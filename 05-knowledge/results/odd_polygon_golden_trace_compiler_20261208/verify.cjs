'use strict';
const a=require('node:assert/strict');
const trim=f=>{while(f.length>1&&f[f.length-1]===0n)f.pop();return f};
const add=(f,g,k=1n)=>trim(Array.from({length:Math.max(f.length,g.length)},(_,i)=>(f[i]??0n)+k*(g[i]??0n)));
const mul=(f,g)=>{const h=Array(f.length+g.length-1).fill(0n);f.forEach((x,i)=>g.forEach((y,j)=>h[i+j]+=x*y));return trim(h)};
const dv=(f,g)=>{const r=[...f],q=Array(f.length-g.length+1).fill(0n);if(g.at(-1)!==1n)throw Error('not monic');
 for(let i=q.length-1;i>=0;i--){q[i]=r[i+g.length-1];for(let j=0;j<g.length;j++)r[i+j]-=q[i]*g[j];}
 if(r.some(Boolean))throw Error('nonzero remainder');return trim(q);};
const D=[[2n],[0n,1n]],dm=n=>{for(let i=D.length;i<=n;i++)D[i]=add(mul([0n,1n],D[i-1]),D[i-2],-1n);return D[n]};
const divisors=n=>Array.from({length:n-2},(_,i)=>i+2).filter(i=>n%i===0);
const cache=new Map();
function P(n){
 if(!cache.has(n)){let p=[1n];for(let j=1;j<=(n-1)/2;j++)p=add(p,dm(j));for(const d of divisors(n))p=dv(p,P(d));cache.set(n,p);}
 return cache.get(n);
}
const signed=n=>P(n).map((c,i)=>((P(n).length-1+i)%2?-c:c));
const evalp=(p,x)=>p.reduceRight((z,c)=>x*z+c,0n);
for(let n of [3,5,7,9,11,13,15,17,21,25,35,49,105]){
 let F=[2n,1n];for(const d of [...divisors(n),n])F=mul(F,mul(signed(d),signed(d)));
 a.deepEqual(F,add(dm(n),[2n]));
}
a.deepEqual([3,5,7,9,15,17].map(n=>signed(n).map(Number)),[[-1,1],[-1,-1,1],[1,-2,-1,1],[-1,-3,0,1],[1,-4,-4,1,1],[1,4,-10,-10,15,6,-7,-1,1]]);
const vl=(x,p)=>{if(!x)return Infinity;let r=0;while(x%p===0n){r++;x/=p;}return r};
for(const p of [5,7,11])for(const j of [1,2]){
 const n=p**j;
 for(let k=-4;k<=4;k++){let x=BigInt(p*k-2);a.equal(vl(evalp(signed(n),x),BigInt(p)),1);
 a.equal(vl(evalp(dm(n),x)+2n,BigInt(p)),k===0?Infinity:1+vl(BigInt(k),BigInt(p))+2*j);}
}
console.log('Verified the primitive signed trace factors and ramified ghost-return law.');
