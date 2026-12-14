// Exact finite verification of the three tent reads on all eight sectors.
import assert from "node:assert/strict";
const Q=[[1,1],[-1,-1],[1,-1],[-1,1]],T=Q.slice(1);
const apex=(u,v,s)=>[s*u,-s*v];
function bLinear(q,m){const [u,v]=Q[q];if(m===0)return [u,-v];if(q===m)return [-u,v];return [0,0];}
for(let q=0;q<4;q++){
 let witness=q===0?[1,1,1,1]:Array.from({length:4},(_,i)=>i===q?-1:0);
 for(let k=0;k<4;k++){
  let p=[0,0];for(let m=0;m<4;m++){let b=bLinear(k,m);p[0]+=witness[m]*b[0];p[1]+=witness[m]*b[1];}
  assert.deepEqual(p,k===q?apex(...Q[q],1):[0,0]);
 }
}
for(const i of [2,3]){
 const [a,b]=Q[i];
 for(let u=-5;u<=5;u++){
   const v=-u;
   assert.equal(-(a*u*u-b*v*v) || 0,-2*a*u*u || 0);
 }
}
console.log("four independent compartment reads; both quadratic diagonal reads verified");