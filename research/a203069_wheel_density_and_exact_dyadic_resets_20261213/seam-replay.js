"use strict";
const pop=n=>{let b=0;while(n){n&=n-1;b++}return b};
let A=[];for(let a=0;a<8;a++)for(let c=0;c<2;c++){
 let m=0;for(let x=0;x<8;x++)if((pop(a&x)%2)^c)m|=1<<x;
 A.push(m);
}
let counts=Array(8).fill(0);
for(let b=0;b<256;b++){
 const L=Array.from({length:8},(_,a)=>A.map(f=>b^f^(1<<a)).sort((u,v)=>pop(u)-pop(v)));
 if(L.reduce((s,x)=>s+pop(x[0]),0)!==8)continue;
 const pi=L[0][0]===0?-1:Math.log2(L[0][0]);
 if(!Number.isInteger(pi)||pi<0||L.some((x,a)=>x[0]!==1<<(a^pi)||pop(x[1])===1))throw Error("join classification");
 counts[pi]++;
}
if(counts.some(x=>x!==16))throw Error(counts);
let min=Infinity;function f(n,s,w,lo){if(!n){if(!s)min=Math.min(min,w);return;}for(let t=lo;t<=8&&t*n<=s;t++)f(n-1,s-t,w+t*t,t);}
f(8,28,0,0);
if(min!==100)throw Error("28-row budget");
const masks=(63*62*60)/(7*6*4),assignments=masks*2**21;
if(masks!==1395||assignments!==2925527040)throw Error("counts");
console.log({joinModes:counts,minimumFiberSquares:min,masks,assignments});
