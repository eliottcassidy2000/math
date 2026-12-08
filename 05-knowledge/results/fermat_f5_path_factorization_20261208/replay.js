'use strict';
const assert=require('node:assert/strict');
function paths(a){const n=a.length,N=1<<n,E=new Float64Array(N*n),h=new Float64Array(N);h[0]=1;for(let s=1;s<N;s++){let k=s;while(k){const b=k&-k;k^=b;const j=31-Math.clz32(b),t=s^b;let m=t,v=t===0?1:0;while(m){const u=m&-m;m^=u;const i=31-Math.clz32(u);if(a[i]&b)v+=E[t*n+i];}E[s*n+j]=v;h[s]+=v;}}return h;}

function profiles(w){let h=1n,z=0n,last=1,Q=2n**BigInt(w.length+1);for(const c of w){const s=Number(c);if(s)h+=z+BigInt(!last);z=2n*z+BigInt(!s);last=s;}
for(let i=0;i<w.length;i++)if(w[i]==="0")for(let j=i+1;j<w.length;j++)if(w[j]==="1"){const d=j-i;Q+=2n**BigInt(w.length-d)*(3n**BigInt(d-1)+1n);}
return [h,Q];}
const A=[44,21,216,210,193,30,163,35];const h=paths(A);
assert.equal(h.at(-1),641);assert.equal(h.reduce((q,x,s)=>q+x*h[h.length-1-s],0),8744);
const [p,q]=profiles("01010101"+"1001".repeat(4));
assert.equal(p,6700417n);assert.equal(q,180947169284n);
assert.equal(641n*p,2n**32n+1n);assert.equal(q*8744n,1582202048219296n);
function isPrime(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2;}
assert(isPrime(641)&&isPrime(Number(p)));
const counts=new Set();let max=0;
for(let k=0;k<1<<15;k++){const a=Array(7).fill(0);for(let j=1,b=0;j<7;j++)for(let i=0;i<j;i++)if(j===i+1||(k>>b++&1))a[i]|=1<<j;else a[j]|=1<<i;
 const x=paths(a).at(-1);if(x>max)max=x;counts.add(x);}
assert(max<641);
for(let L=2;1+2**(L-2)<=641;L++) for(let mask=0;mask<1<<L;mask++)if(!(mask&1)&&(mask>>(L-1)&1)){
 const w=Array.from({length:L},(_,i)=>String(mask>>i&1)).join('');
 assert(profiles(w)[0]!==641n);}
console.log({maxOrder7:max,orders:[34,33],factorQ:String(q*8744n),seamQ:String(4n*2n**32n-2n+2n*3n**32n)});
