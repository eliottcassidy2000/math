"use strict";
// All lifts of additive intersection addresses in ranks up to four.
function lifts(e){
 let q=1<<e,N=e*q,marker=1n<<BigInt(N),pivot=new Map(),ok=true;
 for(let a=0;a<q;a++)for(let b=a+1;b<q;b++){
  let r=marker;
  for(let i=0;i<e;i++)if((a^b)>>i&1)r^=(1n<<BigInt(e*a+i))^(1n<<BigInt(e*b+i));
  for(let j=N-1;j>=0;j--)if(r>>BigInt(j)&1n){
   if(pivot.has(j))r^=pivot.get(j);else{pivot.set(j,r);r=0n;break;}
  }
  if(r)ok=false;
 }
 return ok?2**(N-pivot.size):0;
}
if(JSON.stringify([1,2,3,4].map(lifts))!=="[2,8,64,0]")throw Error("lift count");
const mul=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&8)a^=11}return s;};
const tr=x=>x^mul(x,x)^mul(mul(x,x),mul(x,x));
const Q=v=>{const x=v>>3,y=v&7;return tr(mul(mul(mul(x,x),mul(x,x)),y));};
const seen=new Map();
for(let a=1;a<64;a++)for(let b=a+1;b<64;b++)if(b!==a)for(let c=b+1;c<64;c++){
 if(c===(a^b))continue;
 const U=[a,b,c,a^b,a^c,b^c,a^b^c].sort((x,y)=>x-y);
 if(U.some(v=>(v>>3)!==0&&Q(v)!==1))continue;
 seen.set(U.join(","),U);
}
let sizes={};let D=0;let U=[...seen.values()];
for(let i=0;i<U.length;i++){
 const z=U[i].filter(x=>x<8).length;sizes[z]=(sizes[z]??0)+1;
 for(let j=i+1;j<U.length;j++)if(!U[i].some(x=>U[j].includes(x)))D++;
}
if(U.length!==22||sizes[7]!==1||sizes[3]!==7||sizes[1]!==14||D!==56)throw Error(JSON.stringify([U.length,sizes,D]));
for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)for(let k=j+1;k<U.length;k++)
 if(!U[i].some(x=>U[j].includes(x)||U[k].includes(x))&&!U[j].some(x=>U[k].includes(x)))throw Error("three disjoint");
console.log({lifts:[1,2,3,4].map(lifts),complements:U.length,verticalIntersection:sizes,disjointPairs:D});
