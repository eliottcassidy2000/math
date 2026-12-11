'use strict';
const assert = require('node:assert/strict');
// naive=true ranks bins only by their numerical degrees.
const pack = (sizes,bins,count,h,naive)=>{let W=bins.map(()=>0);const first=b=>sizes.findIndex(e=>e%b===0);for(let i=sizes.length-1;i>=0;i--){const e=sizes[i];let n=count[i];const idx=bins.map((_,j)=>j).filter(j=>e%bins[j][0]===0).sort((j,k)=>naive === "ascending" ? bins[j][0]-bins[k][0] : (naive?0:first(bins[k][0])-first(bins[j][0]))||bins[k][0]-bins[j][0]);for(const j of idx){const [b,I]=bins[j];const take=Math.min(n,I*Math.floor(b*h/e)-W[j]/e);W[j]+=e*take;n-=take;}if(n>0)return false;}return true;};
function brute(sizes,bins,counts,h){
  const bb=bins.flatMap(([b,n])=>Array(n).fill(b)), cap=bb.map(b=>b*h);
  const items=sizes.flatMap((s,i)=>Array(counts[i]).fill(s)).reverse(), bad=new Set();
  function go(i){
    if(i===items.length)return true;
    const key=i+'|'+cap.join(','); if(bad.has(key))return false;
    const e=items[i];
    for(let j=0;j<bb.length;j++)if(e%bb[j]===0&&cap[j]>=e){
      cap[j]-=e; if(go(i+1))return true; cap[j]+=e;
    }
    bad.add(key); return false;
  }
  return go(0);
}
let runs=0;
for(const sizes of [[1,3,6],[1,2,6],[2,6,12],[1,4,12]]){
 const ds=Array.from({length:sizes[2]},(_,i)=>i+1).filter(b=>sizes[2]%b===0);
 for(let m=1;m<(1<<ds.length);m++){
   const bins=ds.filter((_,i)=>m>>i&1).map(b=>[b,1]);
   for(let h=1;h<=6;h++)for(let i=0;i<=3;i++)for(let j=0;j<=3;j++)for(let k=0;k<=3;k++){
     const c=[i,j,k];
     assert.equal(pack(sizes,bins,c,h,false),brute(sizes,bins,c,h));runs++;
   }
 }
}
const sizes=[1,3,6], bins=[[1,2],[2,3],[3,8],[6,116]], c=[1,732,17576];
const results=[false,true,true,true].map((naive,i)=>pack(sizes,bins,c,[147,148,149,150][i],naive));
assert.deepEqual(results,[false,false,false,true]);assert.equal(pack(sizes,bins,c,148,false),true);
console.log({runs,exactMinimum:148,numericalDegreeMinimum:150});
