"use strict";
const abs=a=>a<0n?-a:a,ans=[];
for(const n0 of [0,16,64,256,1024]){
const n=BigInt(n0),two=2n**n,den=(n+1n)*two;let bin=1n,num=0n,check=0n;
for(let j=0n;j<=n;j++){
 num+=abs((n+1n)*bin-two);check+=bin*4n**j;
 if(j<n)bin=bin*(n-j)/(j+1n);
}
if(check!==5n**n)throw Error("artificial-pole row");
ans.push([n0,Number(num*1000000n/den)/1000000]);
}
if(ans[0][1]!==0||ans.at(-1)[1]<1.8)throw Error("TV regression");
console.log({atomVersusUniform:ans,rawPoleGrowth:"5/3 at a=1"});
