"use strict";
const assert=x=>{if(!x)throw Error("check failed")};
const mod=(x,p)=>(x%p+p)%p;
function mul(a,b){let c=0;for(;b;b>>=1,a<<=1){if(a&32)a^=37;if(b&1)c^=a;}return c;}
function pow(a,n){let c=1;for(;n;n>>=1,a=mul(a,a))if(n&1)c=mul(c,a);return c;}
function trace(a){let s=0;for(let i=0;i<5;i++,a=mul(a,a))s^=a;return s;}
const tau=a=>a^1, inv=a=>pow(a,30), F=a=>mul(a,a), r=a=>tau(inv(a));
const X=Array.from({length:30},(_,i)=>i+2);
const orbit=(x,gens)=>{const a=[x],s=new Set(a);for(const u of a)for(const f of gens){const v=f(u);if(!s.has(v)){s.add(v);a.push(v);}}return a;};
assert(new Set(Array.from({length:31},(_,j)=>pow(2,j))).size===31);
assert(orbit(2,[tau,inv,F]).length===30);
assert([0,1].every(b=>X.filter(a=>trace(a)===b).length===15));
for(const x of X){assert(trace(tau(x))===(trace(x)^1));assert(orbit(x,[F]).length===5);assert(orbit(x,[tau,inv]).length===6);assert(r(r(r(x)))===x);assert((x^r(x)^r(r(x)))!==0);}
function orbitSizes(p){
 const X=Array.from({length:p-2},(_,j)=>j+2), I=x=>X.find(a=>mod(a*x,p)===1),T=x=>mod(1-x,p);
 const sizes=[];let seen=new Set();for(const x of X)if(!seen.has(x)){const a=orbit(x,[I,T]);a.forEach(v=>seen.add(v));sizes.push(a.length);}return sizes.sort((a,b)=>a-b).join(",");
}
assert(orbitSizes(13)==="2,3,6"&&orbitSizes(23)==="3,6,6,6"&&orbitSizes(31)==="2,3,6,6,6,6");
const products=s=>Array.from({length:Math.floor(s/2)},(_,i)=>(i+1)*(s-i-1));
const shared=s=>products(s).filter(x=>products(s+1).includes(x)).sort((a,b)=>a-b).join(",");
assert(shared(15)===""&&shared(30)===""&&shared(31)==="220,240");
for(let n=1;n<=100;n++){const S=2*n+1,P=n*(n+1),C=2*P+1,E=P+1;assert(S*S-4*P===1);assert((2*P)**2+S*S===C*C);assert(2*C===S*S+1&&4*E===S*S+3);}
const V=[1,3,8,120], w=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)w.push(Math.sqrt(V[i]*V[j]+1));assert(w.join(",")==="2,3,11,5,19,31");
assert(pow(2,31)===1);
const ord=(a,p)=>{let t=1;for(let i=1;i<p;i++){t=t*a%p;if(t===1)return i;}};
assert(ord(2,241)===24&&481===13*37);
if(typeof console!=="undefined")console.log("F32 torsor, cross-ratio orbits, product bridges and both norm clocks verified");
