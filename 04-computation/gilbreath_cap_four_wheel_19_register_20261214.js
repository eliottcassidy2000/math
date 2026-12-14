"use strict";
function calc(ps,D=65){
 const F=ps.map(p=>(1<<p)-1);
 let live=new Map(),layer=[];
 function seed(w){
  if(w.length<5){for(let g=0;g<=4;g++)seed(w+g);return;}
  let a=Array.from(w,Number),l=[],r=[];while(a.length){l.push(a[0]);r.push(a.at(-1));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
  if(l.at(-1)<2)return;
  let m=[],e=[];for(let j=0;j<ps.length;j++){let x=0,b=1,p=ps[j];for(let g of w){x=(x+2*(+g+1))%p;b|=1<<x;}if(b===F[j])return;m.push(b);e.push(x);}
  live.set(w,{l,r,m,e});
 }
 seed("");let last=[...live.keys()];layer.push([4,live.size]);
 for(let t=5;t<=D&&live.size;t++){
  const next=new Map(),seen=new Set();for(let [w,s] of live)for(let g=0;g<=4;g++)for(let left of [false,true]){
   const key=left?g+w:w+g;if(seen.has(key))continue;seen.add(key);
   let m=[],e=[];for(let j=0;j<ps.length;j++){const p=ps[j],step=2*(g+1)%p,x=(s.e[j]+step)%p,o=s.m[j];
        const z=left?(((o<<step)|(o>>>(p-step)))&F[j])|1:o|(1<<x);
        if(z===F[j])break;m.push(z);e.push(x);}
   if(m.length!==ps.length)continue;
   const q=[g];for(let v of left?s.l:s.r)q.push(Math.abs(q.at(-1)-v));const tip=q.at(-1);
   if(tip>1)next.set(key,{l:left?q:s.l.concat(tip),r:left?s.r.concat(tip):q,m,e});
  }
  live=next;layer.push([t,live.size]);if(live.size)last=[...live.keys()];if(live.size>50000)break;
 }
 return {layer,last};
}
const P=[3,5,7,11,13,17,19,23];
const a=[13,17,19,23].map(p=>calc(P.filter(q=>q<=p)));
if(a.map(x=>[x.layer.at(-1)[0],x.last.length].join(':')).join()!=="62:8,47:16,46:40,46:4")throw Error("nested wheel");
if(Math.max(...a[2].layer.map(x=>x[1]))!==6198)throw Error("peak");
const essential=[11,13,17,19].map(p=>calc(P.filter(q=>q<=19&&q!==p),46));
if(essential.map(x=>x.layer.at(-1)[1]).join()!=="920,32,22,16")throw Error("essential primes");
console.log({layers:a.map(x=>x.layer),last:a.map(x=>x.last),essential:essential.map(x=>x.last[0])});
