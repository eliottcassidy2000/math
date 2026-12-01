"use strict";
const assert=require("node:assert/strict");
const {study,align}=require("../metagraph_black_line_bundles_20261201/replay.js");
function select(n){
 const groups=[[],[]];
 study(n,e=>{
   if(e.type!==2)return;
   const k=e.m.slice().sort((a,b)=>a-b).join(",");
   if(k==="2,7")groups[0].push(e);
   if(k==="3,5")groups[1].push(e);
 });
 return groups;
}
for(const n of [5,6,7])assert.deepEqual(select(n).map(a=>a.length),[0,0]);
const [big,small]=select(8);
assert.deepEqual([big.length,small.length],[4,18]);
const stars=big.flatMap(x=>small.filter(y=>x.a!==x.b&&y.a!==y.b&&[x.a,x.b].some(v=>v===y.a||v===y.b)).map(y=>[x,y]));
assert.equal(stars.length,5);
const chain=[22069,22321,50804,52787,20273];
const expected=[[5,3],[2,7],[5,3],[2,7]];
let total=1, diff=1;
for(let i=0;i<4;i++){
 const a=Math.min(chain[i],chain[i+1]),b=Math.max(chain[i],chain[i+1]);
 const edge=[...big,...small].find(e=>e.a===a&&e.b===b);
 assert.deepEqual(edge.m,expected[i]);
 assert.equal(align(8,a,b)[5],edge.m[0]);
 assert.equal(align(8,a,edge.converses[1])[5],edge.m[1]);
 total*=edge.m[0]+edge.m[1];
 diff*=edge.m[0]-edge.m[1];
}
assert.deepEqual([(total+diff)/2,(total-diff)/2],[2642,2542]);
console.log({fourVersusEighteen:[big.length,small.length],stars:stars.length,chain,total,diff});
