"use strict";
const A=require("node:assert/strict"), X=10_000_000,L=256_000_000;
const f=n=>n*(n+1)*(n+2)*(n+3)/24, coins=[];
for(let n=1;f(n)<=L;n++)coins.push(f(n));
const D=new Uint8Array(X+1),mask=new Uint32Array((X>>>5)+1),out=new Uint32Array((L>>>5)+1);
const holes8=[],tail=Array(9).fill(0);
mask[0]=1;
for(let n=1;n<=X;n++){
 let m=D[n-1]+1;
 for(let j=1;j<coins.length&&coins[j]<=n;j++){
  const a=D[n-coins[j]]+1;if(a<m)m=a;
 }
 D[n]=m;A.ok(m<=8);
 if(m<=5)mask[n>>>5]|=1<<(n&31);
 if(m===8)holes8.push(n);
 for(let t=5;t<m;t++)tail[t]=n;
}
A.deepEqual(holes8,[64,99,119,189,314,774]);A.equal(tail[6],1575319);
for(const s of coins){
 const w=s>>>5,b=s&31;
 if(!b){for(let j=0;j<mask.length&&j+w<out.length;j++)out[j+w]|=mask[j];continue;}
 for(let j=0;j<mask.length&&j+w<out.length;j++){
  const y=mask[j];out[j+w]|=y<<b;
  if(j+w+1<out.length)out[j+w+1]|=y>>>(32-b);
 }
}
const vals=[];
for(let a=0;a<coins.length;a++)for(let b=0;b<=a;b++){
 const s=coins[a]+coins[b];if(s>L)break;vals.push(s);
}
const P=[...new Set(vals)].sort((a,b)=>a-b);
function firstGE(x){let l=0,h=P.length;while(l<h){let m=(l+h)>>>1;if(P[m]<x)l=m+1;else h=m;}return l;}
let count=0,max=0,hardest=0;
for(let n=X+1;n<=L;n++)if(((out[n>>>5]>>>(n&31))&1)===0){
 count++;
 let j=firstGE(n-X),depth=0;
 while(j<P.length&&P[j]<=n&&D[n-P[j]]>4){j++;depth++;}
 if(j===P.length||P[j]>n)throw Error("First unverified N: "+n);
 if(depth>max){max=depth;hardest=n;}
}
A.equal(count,1661278);A.equal(max,634);A.equal(hardest,106979864);
const S=i=>i*(i+1n)*(i+2n)*(i+3n)/24n;
function grow(L,H){
 const w=H-L+1n;
 for(let i=1n;;i++)if(S(i+1n)-S(i)>w)return [i,H+S(i)];
}
const [i,H]=grow(1575320n,256000000n),[j,Z]=grow(775n,H);
A.deepEqual([i,H,j,Z],[1150n,73512085600n,7611n,139999364774101n]);
console.log({X,L,count,max,hardest,seven:String(H),eight:String(Z)});
