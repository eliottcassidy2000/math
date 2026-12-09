
function model(n){
const arcs=[];for(let a=0;a<n;a++)for(let b=a+2;b<n;b++)arcs.push([a,b]);const d=arcs.length,M=(1<<d)-1;
const perm=arcs.map(([a,b])=>arcs.findIndex(([c,e])=>c===n-1-b&&e===n-1-a));
function R(j){return perm.reduce((r,p,i)=>r|(((j>>i)&1)<<p),0)}
const q=Array.from({length:M+1},(_,j)=>Math.min(j,M^j,R(j),M^R(j)));
return {arcs,d,M,perm,q,R}}
function inspect(n){
const {d,M,perm,q,R,arcs}=model(n),N=M+1;
const count=ds=>new Set(q.map((_,j)=>ds.map(x=>q[(j+x)&M]).join())).size;
let two=[],dist={};for(let k=1;k<N;k++){const c=count([0,k]);if(c===N)two.push(k);dist[c]=(dist[c]||0)+1;}
let firstContiguous=1;while(count(Array.from({length:firstContiguous},(_,i)=>i))<N)firstContiguous++;
let three=[];if(!two.length)for(let a=1;a<N;a++)for(let b=a+1;b<N;b++)if(count([0,a,b])===N)three.push([a,b]);
let fibers={};for(let i=0;i<N;i++)(fibers[q[i]]??=[]).push(i);
let adaptive={},worst=0;
for(const [label,A] of Object.entries(fibers)){
 let choices=[];for(let k=1;k<N;k++)if(new Set(A.map(j=>q[(j+k)&M])).size===A.length)choices.push(k);
 adaptive[label]=choices;worst=Math.max(worst,choices.length?2:3);
}
return {n,arcs,perm,N,firstContiguous,two,dist,three:three.length,firstThree:three.slice(0,6),worst,hard:Object.entries(adaptive).filter(([,v])=>v.length===0).map(([i])=>fibers[i]),fibers};
}

const {arcs,M,q}=model(5),P=[];
function ps(a=[]){if(a.length===5){P.push(a);return}for(let j=0;j<5;j++)if(!a.includes(j))ps([...a,j]);}ps();
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const canon=Array.from({length:64},(_,x)=>{
 function a(i,j){if(i>j)return 1-a(j,i);const k=arcs.findIndex(([u,v])=>u===i&&v===j);return k<0?1:(x>>k)&1}
 let v=1024;
 for(const p of P){let y=pairs.reduce((u,[i,j],k)=>u|(a(p[i],p[j])<<k),0);v=Math.min(v,y,1023-y)}
 return v;
});
function test(q,n=2){
 let best=0,good=[],counts={};
 function f(ds,start){if(ds.length===n){
  const c=new Set(q.map((_,j)=>ds.map(x=>q[(j+x)&63]).join())).size;
  if(c>best){best=c;good=[]}if(c===best)good.push(ds.slice());counts[c]=(counts[c]||0)+1;return;}
  for(let k=start;k<64;k++) f([...ds,k],k+1);
 } f([0],1);
 return {best,good:good.slice(0,20),total:good.length,counts};
}
let y=4;const bq=canon.map(()=>{let z=q[y];y=(9*y-21)&63;return z;});y=4;const bn=canon.map(()=>{let z=canon[y];y=(9*y-21)&63;return z;});

const assert=(b,m)=>{if(!b)throw Error(m)};
const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
assert(new Set(q).size===20 && new Set(canon).size===10,"sizes");
assert(same(inspect(5).two,[16,20,24,28,36,40,44,48]),"exponent edge probes");
assert(same(test(bq).good.map(x=>x[1]),[6,14,15,16,17,24,26,27,37,38,40,47,48,49,50,58]),"aliquot edge probes");
for(const n of [canon,bn])assert(test(n).best===44 && test(n,3).best===64,"node probe minimum");
assert(test(canon,3).total===15 && test(bn,3).total===30,"node triple counts");
for(const [r,n,m] of [[q,canon,61],[bq,bn,60]]){
 let best=0;for(let k=0;k<64;k++)best=Math.max(best,new Set(r.map((v,j)=>[v,n[(j+k)&63]].join())).size);
 assert(best===m,"hybrid best");
}
const G=(g,x)=>(g&1?15:0)^(g&2?((x&1)<<3)|((x&2)<<1)|((x&4)>>1)|((x&8)>>3):x), T=x=>(x+4)%16;
let pairs4=[];
for(let g=0;g<4;g++)for(let j=0;j<4;j++) {
 const X=Array.from({length:16},(_,x)=>x).filter(x=>T(G(g,x))===G(j,T(x)));
 if(X.length)pairs4.push([g,j]);
}
assert(same(pairs4,[[0,0],[0,2],[0,3],[2,0],[2,3],[3,0],[3,2]]),"all-order boundary table");
assert(inspect(6).two.includes(256),"n=6");
console.log({order5:inspect(5).two,aliquot2:test(bq).good,ordinaryNode3:test(canon,3).total,aliquotNode3:test(bn,3).total,pairs4});
