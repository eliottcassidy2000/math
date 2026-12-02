"use strict";
const assert=require("node:assert/strict");
const C=(n,k)=>{if(n<k||k<0)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function P(d,m){let z=0n;for(let j=0;(d+1)*j<m;j++){const n=m-(d+1)*j;z+=BigInt(n)+BigInt(j)*C(n,2);}return z;}
for(let d=0;d<=8;d++){
 let u=1n;const R=[u];for(let m=1;m<=140;m++)R.push(R[m-1]+(R[m-d-1]??1n));
 for(let m=0;m<=140;m++){const gap=R[m]-1n-P(d,m);assert(m<2*d+5?gap===0n:gap>0n);if(m===2*d+5)assert.equal(gap,1n);}
}
for(let m=0;m<=100;m++) assert.equal(P(0,m),[1,2,3,4].reduce((z,j)=>z+C(m,j),0n));
assert.deepEqual(Array.from({length:10},(_,i)=>Number(P(1,i+1))),[1,2,4,7,12,20,32,50,75,110]);
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const g=[11,9,7,6,5,1,0].reduce((x,i)=>x|(1<<i),0),octads=[];
for(let a=0;a<4096;a++){
 let x=0;for(let j=0;j<12;j++)if(a&(1<<j))x^=g<<j;
 x|=(pop(x)%2)<<23;
 if(pop(x)===8)octads.push(x);
}
assert.equal(octads.length,759);
const full=(1<<24)-1,seen=new Set();
for(const x of octads)for(let y=x;y;y=(y-1)&x)if(pop(y)===5){assert(!seen.has(y));seen.add(y);}
assert.equal(BigInt(seen.size),C(24,5));
const O=octads[0];
let T=O;while(pop(T)>4)T&=T-1;
const sextet=[T,...octads.filter(x=>(x&T)===T).map(x=>x^T)];
assert.equal(sextet.length,6);let joined=0;
for(const b of sextet){assert.equal(pop(b),4);assert.equal(joined&b,0);joined|=b;}
assert.equal(joined,full);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)assert(octads.includes(sextet[i]|sextet[j]));
let a=0,b=1;const fib=[];
for(let n=0;n<120;n++){fib.push(a);[a,b]=[b,(a+b)%30];}
const hist=[{}, {}, {}, {}];
for(let j=0;j<24;j++)if(j%3){assert.equal((fib[(5*j+60)%120]+fib[5*j])%30,0);const h=hist[j%4],f=fib[5*j];h[f]=(h[f]||0)+1;}
assert.deepEqual(hist,[{15:4},{5:2,25:2},{5:2,25:2},{5:2,25:2}]);
console.log("Verified the staggered gaps, Pisano tetrads, and the Golay quintet/sextet census.");
