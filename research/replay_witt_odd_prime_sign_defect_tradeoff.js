"use strict";
const check=x=>{if(!x)throw Error("defect certificate")};
function partitions(k,m=k,p=[]){if(k===0)return [p];let r=[];for(let b=1;b<=Math.min(k,m);b++)r.push(...partitions(k-b,b,[...p,b]));return r;}
for(const M of [3,5,7,15,35])for(let k=1;k<=14;k++){
 const r=M*k,z=partitions(k);
 const product=p=>p.reduce((x,a)=>x*BigInt(M*a-1),1n);
 const best=z.map(product).reduce((a,b)=>a<b?a:b);
 const b=BigInt(r-1),c=2n**BigInt(k);
 check(best===(M===3&&c<b?c:b));
 for(let B=1;B<=k+2;B++){
  const best=z.filter(p=>p.length<=B).reduce((v,p)=>Math.min(v,Math.max(...p)*M-1),Infinity);
  check(best===M*Math.ceil(k/B)-1);
  const parts=Array.from({length:Math.min(k,B)},(_,i)=>Math.floor(k/Math.min(k,B))+(i<k%Math.min(k,B)));
  const delta=Array.from({length:r+1},(_,i)=>1-M*(parts[i]||0));
  check(delta.reduce((a,b)=>a+b,0)===1&&Math.max(...delta.map(Math.abs))===best);
 }
}
