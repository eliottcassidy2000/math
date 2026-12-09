"use strict";
const p=11, id=Array.from({length:p},(_,i)=>i), key=x=>x.join(",");
const mul=(x,y)=>y.map(i=>x[i]);
const pack=(...cycles)=>{const v=id.slice();for(const c of cycles)for(let j=0;j<c.length;j++)v[c[j]-1]=c[(j+1)%c.length]-1;return v};
const shape=x=>{const s=new Set(),v=[];for(let j=0;j<p;j++)if(!s.has(j)){let n=0,k=j;do{s.add(k);n++;k=x[k]}while(k!==j);v.push(n)}return v.sort((a,b)=>a-b).join(",")};
const closure=(...g)=>{const q=[id],s=new Set([key(id)]);for(let i=0;i<q.length;i++)for(const y of g){const x=mul(q[i],y),k=key(x);if(!s.has(k)){s.add(k);q.push(x)}}return q};
const a=pack([2,10],[4,11],[5,7],[8,9]), b=pack([1,4,3,8],[2,5,6,9]), c=mul(a,b);
const G=closure(a,b), branches={}, mulOrbit=[];
for(const x of G)if(shape(x)==="1,1,1,2,2,2,2"){
  const y=mul(x,c), sh=shape(y);
  if(sh==="1,1,3,3,3"||sh==="1,1,1,4,4"){
    const k=closure(x,y).length;
    const j=sh==="1,1,3,3,3"?3:4;
    if(!branches[j])branches[j]={};
    branches[j][k]=(branches[j][k]||0)+1;
  }
}
let order=id.slice(), gpow=[];
for(let j=0;j<p;j++){gpow.push(order);order=mul(order,c);}
for(let t=1;t<p;t++)for(const x of G)if(key(mul(x,c))===key(mul(gpow[t],x))){mulOrbit.push(t);break}
const out={groupOrder:G.length,branches,mulOrbit};

function eq(x,y){if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify({x,y}));}
eq(out,{groupOrder:7920,branches:{3:{660:11},4:{7920:11}},mulOrbit:[1,3,4,5,9]});
const mod=(a,p)=>(a%p+p)%p;
function multOrder(x,p){let y=x,n=1;while(y!==1){y=y*x%p;n++}return n}
function gram(p,h){
  const w=Array.from({length:p-1},(_,i)=>i+1).find(x=>multOrder(x,p)===p-1);
  const P=[1];for(let i=1;i<p-1;i++)P.push(P.at(-1)*w%p);
  const k=(p-1)/h,B=Array.from({length:k},(_,i)=>P.filter((x,j)=>j%k===i));
  const G=B.map(A=>B.map(C=>A.reduce((s,x)=>s+C.reduce((z,y)=>z+(mod(x-y,p)===0?p-1:-1),0),0)/h));
  eq(G,B.map((_,i)=>B.map((_,j)=>(i===j?p:0)-h)));
  return {p,h,k}
}
console.log(JSON.stringify({out,periodGram:[[5,2],[11,5],[13,4],[23,11],[59,29],[71,35]].map(([p,h])=>gram(p,h))}));
