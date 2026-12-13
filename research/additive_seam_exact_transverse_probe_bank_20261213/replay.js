'use strict';
const assert=(x,m)=>{if(!x)throw Error(m)};
const dot=(a,b)=>((a&b).toString(2).replaceAll('0','').length)&1;
function verify(labels,edges){
 let Adj=Array.from({length:labels.length},()=>[]),uniq=new Set();
 edges.forEach(([a,b],i)=>{
  let key=Math.min(a,b)+','+Math.max(a,b);
  assert(a!==b&&!uniq.has(key),'simple bank');uniq.add(key);
  const d=labels[a]^labels[b];assert(d>0&&d<8,'test direction');
  Adj[a].push([i,d]);Adj[b].push([i,d]);
 });
 const sig=new Set();
 Adj.forEach((star,i)=>{
  for(let beta=1;beta<8;beta++){
   const s=star.filter(([_,d])=>dot(beta,d)).map(([e])=>e).join(',');
   assert(s&&!sig.has(s),'missed or duplicate signature: '+[i,beta,s]);sig.add(s);
  }
 });
 return {edges:edges.length,classes:Array.from({length:8},(_,i)=>labels.filter(x=>x===i).length),signatures:sig.size};
}
const base8=[[0,3],[0,5],[0,7],[1,3],[1,5],[1,6],[2,5],[2,6],[2,7],[4,3],[4,6],[4,7],[3,5],[6,7]];
const high32=[0,1,0,6,4,1,2,7,2,3,6,5,7,3];
const low32=[[[4,5,9],[7,11,13]],[[2,7,8],[10,12,13]],[[0,3,5],[9,10,11]],[[1,2,3],[4,8,12]],[[1,3,6],[7,8,10],[11,12,13]],[[0,3,4],[2,5,9],[6,7,13]],[[0,6,11],[4,8,12]],[[1,2,6],[5,9,10]]];
const labels32=[...high32],edges32=[[0,1]];
low32.forEach((groups,phase)=>{
 for(const three of groups){
  const j=labels32.length;labels32.push(phase);
  for(const i of three)edges32.push([i,j]);
 }
});
let L=[],A=[];
for(let u=0;u<8;u++){
 const off=L.length;
 for(let j=0;j<7;j++)L.push(u^j);
 for(let a=0;a<4;a++)for(let b=4;b<7;b++)A.push([off+a,off+b]);
}
const banks=[verify(Array.from({length:8},(_,i)=>i),base8),verify(labels32,edges32),verify(L,A)];
assert(banks[0].edges===14&&banks[0].classes.every(x=>x===1),'8-row bank');
assert(banks[1].edges===55&&banks[1].classes.every(x=>x===4),'32-row bank');
assert(banks[2].edges===96&&banks[2].classes.every(x=>x===7),'balanced bank');
for(let n=3;n<=20;n++){
 const q=2**n,m=q/8,r=m%7;
 const last=({1:14,2:28,4:55})[r];
 assert(96*((m-r)/7)+last===Math.ceil(12*q/7),'dyadic total '+q);
}
console.log({banks,checkedRanks:[3,20]});
