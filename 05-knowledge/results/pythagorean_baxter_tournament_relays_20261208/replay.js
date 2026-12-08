"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)};
function swapped(w,i){const a=[...w];[a[i],a[i+1]]=[a[i+1],a[i]];return a.join("");}
function route(word){
 let v=new Map([["123",1n]]);
 for(const [i,a,b] of word){
  const z=new Map(),add=(k,w)=>z.set(k,(z.get(k)||0n)+w);
  for(const [k,w] of v){add(k,a*w);add(swapped(k,i),b*w);}
  v=z;
 }
 return v;
}
const equal=(a,b)=>a.size===b.size&&[...a].every(([k,x])=>b.get(k)===x);
function YB(a,b){
 const [p,q]=a,[r,s]=b,H=[p*r,q*r+s*p];
 return [route([[0,...a],[1,...H],[0,...b]]),route([[1,...b],[0,...H],[1,...a]])];
}
for(let a=0n;a<=15n;a++)for(let b=0n;b<=15n;b++)ck(equal(...YB([1n,a],[1n,b])),"parameter braid");
const ex=YB([1n,9n],[1n,16n]);ck(equal(...ex),"345 braid");
ck(equal(...YB([1n,1n],[16n,9n])),"neutral rational braid");
const L=route([[0,1n,1n],[1,1n,1n],[0,1n,1n]]),R=route([[1,1n,1n],[0,1n,1n],[1,1n,1n]]);
ck([...L].every(([k,x])=>x-R.get(k)===(k==="213"?1n:k==="132"?-1n:0n)),"constant neutral defect");
for(let u=2;u<50;u++)for(let v=1;v<u;v++){
 const a=u*u-v*v,b=2*u*v,h=u*u+v*v;
 ck(a*a+b*b===h*h,"single relay Pythagoras");
}
console.log({sqrtParameters:[3,4,5],leftAndRight:[...ex[0]].map(([a,w])=>[a,String(w)]),mass:"4420",constantNeutralDefect:[...L].filter(([k,x])=>x!==R.get(k)).map(([k,x])=>[k,String(x-R.get(k))])});
