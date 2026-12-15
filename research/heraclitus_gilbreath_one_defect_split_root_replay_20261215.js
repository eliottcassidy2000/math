"use strict";
const mod=(n,q)=>(n%q+q)%q;
function longestCyclic(q,mark){
 let run=0,m=0;
 for(let k=0;k<2*q;k++){run=mark(k%q)?run+1:0;m=Math.max(m,run);}
 return Math.min(m,q);
}
function check(q){
 const chi=Array(q).fill(-1), inv2=(q+1)/2;chi[0]=0;
 for(let j=1;j<q;j++)chi[j*j%q]=1;
 const B=Math.max(longestCyclic(q,k=>chi[k]===1),longestCyclic(q,k=>chi[k]===-1));
 let D1, maxSmall=0, splitMax=[0,0],nonsplitMax=[0,0], bestPrefix=[];
 for(let x=1;x<q;x++){
  const X=(2*x)%q;
  const J=longestCyclic(q,k=>{const t=mod(-1-4*k,q);return chi[mod(t*t-8*x,q)]===-1;});
  const split=chi[X]===1;
  if(J>(split?splitMax:nonsplitMax)[0]){if(split)splitMax=[J,x];else nonsplitMax=[J,x];}
  if(!split)continue;
  let D=1;while(D*D%q!==X)D++;
  if(J>D*(2*B-1))throw Error(JSON.stringify([q,x,D,J,B]));
  if(D===1)D1=J;
  if(D<=Math.floor(q**0.25))maxSmall=Math.max(maxSmall,J);
  if(D<=16)bestPrefix.push([D,J]);
 }
 return {q,B,D1,maxSmall,splitMax,nonsplitMax,bestPrefix:bestPrefix.sort((a,b)=>a[0]-b[0])};
}
globalThis.smallRootRuns = [23,127,509,1009,2003,4001].map(check);
"use strict";

function exact(q) {
 const inv=new Int32Array(q), chi=new Int8Array(q);inv[1]=1;
 for(let j=1;j<q;j++)chi[j*j%q]=1;
 for(let j=2;j<q;j++)inv[j]=mod(-Math.floor(q/j)*inv[q%j],q);
 const mn=new Int32Array(q), mx=new Int32Array(q), i2=inv[2], winners={split:[0],nonsplit:[0],small:[0],D1:[0],zero:[0]};
 for(let x=0;x<q;x++){
  mn.fill(q);mx.fill(-1);
  if(x===0){mn.fill(0);mx.fill(0);}
  for(let j=1;j<q;j++){
   const k=mod(mod(x+j*(j-1)*i2,q)*inv[2*j%q],q);
   mn[k]=Math.min(mn[k],j);mx[k]=Math.max(mx[k],j);
  }
  let a=-1,last=-1,count=0,best=0;
  for(let k=0;k<q;k++)if(mx[k]>=0){const lo=k*q+mn[k],hi=k*q+mx[k];if(a<0)a=lo;if(last>=0)best=Math.max(best,lo-last-1);best=Math.max(best,hi-lo-1);last=hi;count++;}
  best=Math.max(best,a+q*q-last-1);
  let ks, D=0;if(x===0)ks=["zero"];else if(chi[2*x%q]===0)ks=["nonsplit"];else{D=1;while(D*D%q!==2*x%q)D++;ks=["split"];if(D<=Math.floor(q**0.25))ks.push("small");if(D===1)ks.push("D1");}
  for(const k of ks)if(best>winners[k][0])winners[k]=[best,x,D];
 }
 return {q,winners};
}
const results = [23,127,509,1009,2003,4001].map(exact);
if(JSON.stringify(results)!=="[{\"q\":23,\"winners\":{\"split\":[221,2,2],\"nonsplit\":[143,5,0],\"small\":[221,2,2],\"D1\":[105,12,1],\"zero\":[22,0,0]}},{\"q\":127,\"winners\":{\"split\":[1541,13,36],\"nonsplit\":[1279,106,0],\"small\":[954,2,2],\"D1\":[880,64,1],\"zero\":[126,0,0]}},{\"q\":509,\"winners\":{\"split\":[7657,170,159],\"nonsplit\":[8240,138,0],\"small\":[5470,259,3],\"D1\":[4240,255,1],\"zero\":[508,0,0]}},{\"q\":1009,\"winners\":{\"split\":[17063,261,391],\"nonsplit\":[19444,923,0],\"small\":[12026,509,3],\"D1\":[8394,505,1],\"zero\":[1008,0,0]}},{\"q\":2003,\"winners\":{\"split\":[44207,114,670],\"nonsplit\":[39550,415,0],\"small\":[22346,18,6],\"D1\":[19751,1002,1],\"zero\":[2002,0,0]}},{\"q\":4001,\"winners\":{\"split\":[94651,3537,1992],\"nonsplit\":[124990,185,0],\"small\":[50843,8,4],\"D1\":[37224,2001,1],\"zero\":[4000,0,0]}}]") throw Error('gap census');
console.log(results, globalThis.smallRootRuns);