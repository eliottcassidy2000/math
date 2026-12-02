"use strict";
const assert=require("node:assert/strict");
const good=[1,3,4,5,6,8];
const count={};
let x=0,y=1;
for(let n=0;n<120;n++){
 if(x%10===5)count[x]=(count[x]||0)+1;
 [x,y]=[y,(x+y)%30];
}
assert.deepEqual(count,{5:6,15:4,25:6});
for(let a=1;a<=3;a++)for(let k=1;k<=5;k++){
 const f=5**a,N=2*f*3**k,P=8*f*3**Math.max(1,k-1),seq=[];
 let x=0,y=1,j=0;const hit=new Set();
 do{seq.push(x);if(x%2===1&&x%f===0)hit.add(x);[x,y]=[y,(x+y)%N];j++;}while(x||y!==1);
 assert.equal(j,P);
 for(let i=0;i<P;i++)if(seq[i]%f===0)assert.equal((seq[(i+P/2)%P]+seq[i])%N,0);
 const expect=Array.from({length:3**k},(_,i)=>(2*i+1)*f).filter(t=>k===1||good.includes(t%9));
 assert.deepEqual([...hit].sort((u,v)=>u-v),expect);
}
const first=[null,null];let a=0,b=1;
for(let n=0;n<25;n++){
 if(a%10===5)for(let r=0;r<2;r++)if(first[r]===null&&[0,r===1?2:1].includes(a%3))first[r]=a;
 [a,b]=[b,a+b];
}
assert.deepEqual(first,[55,5]);
console.log("Verified half-period action, complete filtered images, and least Fibonacci coefficients.");
