"use strict";
// Exhaust all bad depth-38 words after the four singleton vetoes.
// Run: node 04-computation/gilbreath_two_hot_wheel_clutter_20261214.js
const D=38, mandatory=[3,5,7,23], other=[11,13,17,19,29,31,37];
const seed=["000301103213114400030330303313022203033","202122013132131202212223131013104021802","012021012322212021201322212021024322812","010132122322212021087012310123222123101"];
const all=mandatory.concat(other);
const row=()=>Array.from({length:D+1},()=>new Uint8Array(D+1));
const l=row(),r=row(),end=row(),mask=Array.from({length:D+1},()=>new Uint32Array(4));
const full=mandatory.map(p=>(1<<p)-1), digits=[4,0,3,2,1,6,5,7,8,9];
const counted=[new Map(),new Map()];let nodes=0;
function exhaustion(w,ps){
  const offsets=[0];for(const g of w)offsets.push(offsets.at(-1)+1+Number(g));
  return ps.filter(p=>new Set(offsets.map(t=>t%p)).size===p);
}
function apex(w){
  let a=Array.from(w,Number);
  while(a.length>1)a=a.slice(1).map((g,i)=>Math.abs(g-a[i]));
  return a[0];
}
function add(d,g,left) {
  const t=d-1, dst=(left?l:r)[d], src=(left?l:r)[t], opp=left?r:l;
  dst[0]=g;
  for(let i=0;i<d;i++)dst[i+1]=Math.abs(dst[i]-src[i]);
  if(d>=4&&(dst[d]<2||(left&&dst[d-1]>=2)))return false;
  for(let j=0;j<4;j++){
    const p=mandatory[j], s=(g+1)%p, e=(end[t][j]+s)%p, m=mask[t][j];
    const next=left?(((m<<s)|(m>>>(p-s)))&full[j])|1:m|(1<<e);
    if(next===full[j])return false;
    mask[d][j]=next;end[d][j]=e;
  }
  opp[d].set(opp[t].subarray(0,d));opp[d][d]=dst[d];return true;
}
function visit(d,w,hot,has9){
  nodes++;
  if(d===D){
    const key=exhaustion(w,other).join(",");
    for(let i=Number(has9);i<2;i++){
      const m=counted[i];
      if(m.has(key))m.get(key)[0]++;
      else m.set(key,[1,w]);
    }
    return;
  }
  for(const g of digits)if(hot+Number(g>=4)<=2){
    if(add(d+1,g,false))visit(d+1,w+g,hot+Number(g>=4),has9||g===9);
    if(d>=4&&add(d+1,g,true))visit(d+1,g+w,hot+Number(g>=4),has9||g===9);
  }
}
for(let i=0;i<seed.length;i++){
  const w=seed[i], e=exhaustion(w,all);
  if(w.length!==39||w.includes("9")||Array.from(w).filter(x=>+x>=4).length>2||apex(w)<2||e.length!==1||e[0]!==mandatory[i])throw Error("bad mandatory witness");
}
for(const g of digits){
  for(let j=0;j<4;j++){end[0][j]=(g+1)%mandatory[j];mask[0][j]=1|(1<<end[0][j]);}
  l[0][0]=r[0][0]=g;visit(0,""+g,Number(g>=4),g===9);
}
function minimal(xs){return xs.filter(x=>!xs.some(y=>y!==x&&y.every(z=>x.includes(z))));}
const out=counted.map(m=>{
 const sets=[...m.keys()].map(k=>k?k.split(",").map(Number):[]);
 const clauses=minimal(sets);
 const hits=[];
 for(let s=0;s<1<<other.length;s++){
   const w=other.filter((p,i)=>(s>>i)&1);
   if(clauses.every(c=>c.some(p=>w.includes(p))))hits.push(w);
 }
 return {counts:Object.fromEntries(m),clauses,minimalWheels:minimal(hits)};
});
const expected=[[[11,13],[11,17],[13,17]],[[11,13],[11,17],[13,17,19]]];
if(nodes!==2987427||JSON.stringify(out.map(x=>x.minimalWheels))!==JSON.stringify(expected))throw Error("census changed");
for(const {counts} of out){
 for(const [key,[count,w]] of Object.entries(counts)){
  if(count<=0||w.length!==39||apex(w)<2||exhaustion(w,all).join()!==key)throw Error("class witness failed");
 }
}
console.log(JSON.stringify({nodes,out},null,2));
