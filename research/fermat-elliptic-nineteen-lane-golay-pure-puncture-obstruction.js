#!/usr/bin/env node
'use strict';
// Test the pure five-puncture Golay family for a 19-lane, nine-CM,
// three-erasure bank. A general 19-lane bank must have a named row of
// weight five (Weil, adfaa5d154f22dae15eb0b473c51a7ea89b78356).
// M24 is 5-transitive, so the removed pentad can be coordinates 0..4.
// Its setwise stabilizer is transitive on all weight-five punctured words:
// their octads meet the pentad in three, and the unique parent octad of
// the pentad in four. A8 permutes those four-site intersections
// transitively subject to preserving the pentad; the octad's 2^4
// pointwise stabilizer is transitive on the complementary sixteen
// points and hence on the four octads for each intersection.
// Primary reference for the stabilizer: R. Griess, "Pieces of Eight",
// §4: https://webhomes.maths.ed.ac.uk/~v1ranick/papers/griess2.pdf
const wt=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const p=Uint8Array.from({length:4096},(_,x)=>wt(x)&1);
const g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|3;
const W=Array.from({length:4096},(_,u)=>{let w=0;for(let i=0;i<12;i++)if(u>>i&1)w^=g<<i;return (w|(p[w&4095]^p[w>>>12])<<23)>>>5;});
if(new Set(W).size!==4096||W.filter(w=>wt(w)===3).length!==1)throw Error('parent code');
const rows=[];
for(let r=1;r<W.length;r++)if(wt(W[r])>=4&&wt(W[r])<=6){
 const bad=[];
 // C contains r; the outside weight is the same for u and u+r,
 // so we retain one representative of each nonzero coset modulo r.
 for(let u=1;u<W.length;u++)if(u<(u^r)&&wt(W[u]&~W[r])<=3)bad.push(u);
 rows.push([r,bad]);
}
const [pin,L]=rows.find(([r])=>wt(W[r])===5);
if(rows.length!==420||pin!==17||L.length!==63)throw Error('row counts');
const P=W.map((_,i)=>i).filter(i=>i&&!p[i&pin]);
function rank(xs){let B=[],r=0;for(let x of xs){while(x&&B[31-Math.clz32(x)])x^=B[31-Math.clz32(x)];if(x){B[31-Math.clz32(x)]=x;r++;}}return r;}
const hist={};let planes=0,consistent=0;
for(const x of P){const R=L.filter(v=>!p[x&v]);for(const y of P)if(y>x&&y<(x^y)){
 planes++;
 const Q=R.filter(v=>!p[y&v]);
 // Gaussian consistency test for finding z with z·v=1 for every
 // bad word v not yet excluded by the first two dual equations.
 const E=new Int32Array(12);let ok=true;
 for(const v of Q){let u=v|4096;while(u&4095){const j=31-Math.clz32(u&4095);if(E[j])u^=E[j];else{E[j]=u;break;}}
  if(u===4096){ok=false;break;}}
 if(!ok)continue;consistent++;
 // x,y,z are the lexicographically least successive independent
 // elements of the annihilator, so every rank-three check space
 // orthogonal to pin occurs exactly once.
 for(const z of P)if(z>y&&z<(z^x)&&z<(z^y)&&z<(z^x^y)&&Q.every(v=>p[z&v])){
  const valid=rows.filter(([r,rr])=>!(p[r&x]|p[r&y]|p[r&z])&&rr.every(v=>p[v&x]|p[v&y]|p[v&z])).map(([r])=>r);
  const n=rank(valid);hist[n]=(hist[n]??0)+1;
 }
}}
if(planes!==698027||consistent!==95838||JSON.stringify(hist)!==JSON.stringify({1:11153,2:7012,3:3412,4:2059,5:896,6:648,7:392,8:48}))throw Error('census');
console.log({pin,planes,consistent,eligibleSubcodes:25620,eligibleSpanRank:hist});
