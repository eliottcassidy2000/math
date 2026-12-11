'use strict';
const assert=require('node:assert/strict');
const W=[2n,3n,5n],q=W.length;
const graphs=[
 ['edge',2,[[0,1]],0n],['variance',2,[[0,1],[0,1]],38n],
 ['open',3,[[0,1],[1,2]],0n],['triangle',3,[[0,1],[1,2],[2,0]],160n],
 ['square',4,[[0,1],[1,2],[2,3],[3,0]],722n],
 ['two triangles',5,[[0,1],[1,2],[2,0],[0,3],[3,4],[4,0]],25600n]
];
for(const [name,k,edges,expect] of graphs){
 const lim=1<<(q*k);let total=0n;
 for(let n=0;n<lim;n++){
  let h=1n;
  for(const [i,j] of edges){
   let s=0n;
   for(let p=0;p<q;p++)s+=W[p]*( ((n>>(i*q+p) ^ n>>(j*q+p)) &1) ? -1n:1n);
   h*=s;
  }
  total+=h;
 }
 assert.equal(total,expect*BigInt(lim),name);
}
console.log('exact signed moment replay: edges, paths, simple cycles, and a figure eight');
