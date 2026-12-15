'use strict';
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const ix=(a,b)=>pairs.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
const weight=Uint8Array.from({length:1<<15},(_,x)=>x.toString(2).replaceAll('0','').length);
const seams=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!pairs[i].some(x=>pairs[j].includes(x))){
 let q=0;for(const x of pairs[i])for(const y of pairs[j])q^=1<<ix(x,y);
 seams.push(q);
}
const C=[...new Set(Array.from({length:1024},(_,x)=>seams.reduce((v,s,j)=>v|((weight[s&x]&1)<<j),0)))];
if(C.length!==32)throw Error('image size');
let examined=0;
for(let j=1;j<15;j++){
 const words=C.filter(x=>x&(1|(1<<j))),best=Array(7).fill(16);
 for(let S=0;S<(1<<15);S++){
  let d=7;for(const x of words)d=Math.min(d,weight[x&S]);
  for(let t=1;t<=d;t++)best[t]=Math.min(best[t],weight[S]);
  examined++;
 }
 const expected=[2,weight[seams[0]&seams[j]]===2?3:4,7,9,12,15];
 if(best.slice(1).join()!==expected.join())throw Error('target '+j);
}
console.log(examined);
