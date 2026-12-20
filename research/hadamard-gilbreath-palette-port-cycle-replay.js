#!/usr/bin/env node
"use strict";
const assert = require("node:assert/strict");
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const mul=(g,h)=>P.findIndex(p=>p.every((v,i)=>v===P[g][P[h][i]]));
const inv=P.map((p,g)=>P.findIndex((_,h)=>mul(g,h)===0));
const fix=P.map(p=>p.filter((v,i)=>v===i).length);
for(let k=3;k<=7;k++){
  // Fix the first transport to the identity by a common right translation.
  // Histogram of all k edge readings, normalized by 6^(k-1).
  const rows=new Map(), h=Array(k).fill(0);
  let productTotal=0;
  function visit(j){
    if(j<k){for(let g=0;g<6;g++){h[j]=g;visit(j+1);}return;}
    const z=h.map((g,i)=>fix[mul(g,inv[h[(i+1)%k]])]);
    const key=z.join("");
    rows.set(key,(rows.get(key)||0)+1);
    productTotal+=z.reduce((a,b)=>a*b,1);
  }
  visit(1);
  assert.equal(productTotal,6**(k-1)+2*3**(k-1));
  for(let omit=0;omit<k;omit++){
    const hist=new Map();
    for(const [key,count] of rows){
      const q=key.slice(0,omit)+key.slice(omit+1);
      hist.set(q,(hist.get(q)||0)+count);
    }
    assert.equal(hist.size,3**(k-1));
    for(const [q,n] of hist)assert.equal(n,[...q].reduce((a,x)=>a*({0:2,1:3,3:1}[x]),1));
  }
  console.log(k,6**(k-1),productTotal);
}
