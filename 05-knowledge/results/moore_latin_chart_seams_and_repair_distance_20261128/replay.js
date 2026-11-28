"use strict";
const assert=require("node:assert/strict");
const mod=(x,n)=>(x%n+n)%n;
const A=Array.from({length:50},()=>new Set());
const p=(i,x)=>5*i+mod(x,5),q=(i,x)=>25+p(i,x);
const e=(u,v)=>{A[u].add(v);A[v].add(u);};
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(p(i,x),p(i,x+1));e(q(i,x),q(i,x+2));
 for(let k=0;k<5;k++)e(p(i,x),q(k,x+i*k));
}

let boards=0, contacts=0;
for(let r=0;r<50;r++){
 const H=[...A[r]],P=H.map(h=>[...A[h]].filter(x=>x!==r));
 const link=(x,j)=>P[j].find(y=>A[x].has(y));
 for(let a=0;a<7;a++)for(let d=0;d<7;d++)if(a!==d){
  const U=H.map((_,i)=>i).filter(i=>i!==a&&i!==d);
  // Assign a physical leaf in each branch to each anchored sheet x.
  const norm=P.map((B,i)=>P[a].map(x=>i===a?x:link(x,i)));
  const D=U.map(i=>norm[i].map(z=>norm[d].indexOf(link(z,d))));
  const L=P[a].map((x,k)=>{
   const Y=D.map(row=>norm[d][row[k]]);
   return Y.map((y,i)=>U.map((b,h)=>{
    if(i===h)return i;
    const z=[...A[y]].find(v=>A[norm[b][k]].has(v));
    return U.findIndex(j=>norm[j].includes(z));
   }));
  });
  for(let x=0;x<6;x++){
   boards++;
   for(let b=0;b<5;b++)for(let c=0;c<5;c++)if(b!==c){
    const i=L[x].findIndex(row=>row[b]===c);
    const y=D[c].indexOf(D[i][x]);
    assert.equal(norm[U[c]][y],link(norm[U[b]][x],U[c]));
    const h=L[y].findIndex(row=>row[c]===b);
    assert.equal(D[h][y],D[b][x]);
    contacts++;
   }
  }
 }
}
assert.equal(boards,12600);assert.equal(contacts,252000);
function bounds(d,fullFrozen){
 let vertex=Infinity,edges=Infinity;
 for(let k=2;k<=d-2-fullFrozen;k++){
  const t=Math.max(1+2*k,1+(d-k)**2,1+k*(d-k));
  vertex=Math.min(vertex,t);
  edges=Math.min(edges,t-1+Math.ceil(k/2));
 }
 return [vertex,edges];
}
const thresholds=Array.from({length:4},(_,i)=>bounds(57,i));
assert.deepEqual(thresholds,[[111,138],[163,189],[213,239],[261,286]]);
console.log({boards,contacts,thresholds});
