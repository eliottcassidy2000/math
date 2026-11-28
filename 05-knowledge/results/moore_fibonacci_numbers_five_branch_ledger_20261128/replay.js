"use strict";
const assert=require("node:assert/strict");
const A=Array.from({length:50},()=>new Set());
const p=(i,x)=>5*i+(x+5)%5,q=(i,x)=>25+p(i,x);
const e=(u,v)=>{A[u].add(v);A[v].add(u);};
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(p(i,x),p(i,x+1));e(q(i,x),q(i,x+2));
 for(let k=0;k<5;k++)e(p(i,x),q(k,(x+i*k)%5));
}
let all;
for(let root=0;root<50;root++){
 const H=[...A[root]], L=H.map(h=>[...A[h]].filter(v=>v!==root));
 const P=L.map((X,i)=>L.map((Y,j)=>i===j?null:X.map(x=>{
  const N=Y.map((y,k)=>[y,k]).filter(([y])=>A[x].has(y));
  assert.equal(N.length,1);
  return N[0][1];
 })));
 const bank={},fixed={};
 function walk(w){
  if(w.length<4){for(let i=0;i<7;i++)if(!w.includes(i))walk([...w,i]);return;}
  const row=[];
  for(let z=0;z<7;z++)if(!w.includes(z)){
   const ring=[...w,z,w[0]];
   let f=0;
   for(let x=0;x<6;x++){
    let y=x;for(let j=0;j<5;j++)y=P[ring[j]][ring[j+1]][y];if(y===x)f++;
   }
   row.push(f);fixed[f]=(fixed[f]||0)+1;
  }
  assert.equal(row.reduce((a,b)=>a+b,0),6);
  const key=row.sort((a,b)=>a-b).join("");bank[key]=(bank[key]||0)+1;
 }
 walk([]);
 if(!all)all=[bank,fixed];
 else {for(const [i,obj] of [bank,fixed].entries())for(const k of new Set([...Object.keys(obj),...Object.keys(all[i])]))assert.equal(obj[k],all[i][k]);}
}
console.log(all);

assert.equal(all[0]["222"],840);assert.equal(all[1]["2"],2520);
const leafPentagons=d=>d*(d-1)*(d-2)*(d-3)*(d-1)/10;
assert.equal(leafPentagons(7),504);assert.equal(leafPentagons(57),53089344);
