"use strict";
const R=[1,2,3,4,5],I=[0,...R],M=[],ck=(x,m)=>{if(!x)throw Error(m)};
for(const e of R){
 const [a,b,c,d]=R.filter(x=>x!==e);
 for(const [i,j,k,l] of [[a,b,c,d],[a,c,b,d],[a,d,b,c]]){
  const g=[...I];g[i]=j;g[j]=i;g[k]=l;g[l]=k;M.push({name:`${i}${j}|${k}${l}`,g,e});
 }
}
const mult=(a,b)=>b.map(x=>a[x]),key=a=>a.join("");
function order(a){let b=a,k=1;while(key(b)!==key(I)){b=mult(a,b);k++}return k;}
function size(ops){let L=[I],s=new Set([key(I)]);for(const x of L)for(const y of ops){const a=mult(x,y);if(!s.has(key(a))){s.add(key(a));L.push(a)}}return L.length}
const census={};const examples={};
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)for(let k=j+1;k<15;k++){
 const ms=[M[i],M[j],M[k]],ops=ms.map(x=>x.g),[a,b,c]=ops;
 const u=order(mult(a,b)),v=order(mult(a,c)),w=order(mult(b,c)),sig=[u,v,w].sort().join("");
 const t=order(mult(mult(a,b),c)),n=size(ops);
 const key=sig+"/"+t+"/"+n;
 census[key]=(census[key]??0)+1;
 if(sig==="555")examples[t]??=ms.map(x=>x.name);
 if(u===5)ck((t===2)===(n===10),"normalizer test");
}
ck(Object.values(census).reduce((a,b)=>a+b,0)===455,"total");
ck(Object.entries(census).filter(([k])=>k.endsWith("/60")).reduce((a,[,v])=>a+v,0)===380,"A5");
ck(census["222/1/4"]===5&&census["333/2/6"]===10&&census["555/2/10"]===60,"proper");
console.log({census,examples});
