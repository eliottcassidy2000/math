'use strict';
const assert=require('node:assert/strict');

const H=72,g=729;
const L=Array.from({length:H+1},()=>new Float64Array(g).fill(Infinity));
const R=Array.from({length:H+1},()=>new Float64Array(g).fill(Infinity));
L[0][0]=R[0][0]=0;
for(let h=0;h<=H;h++)for(let s=0;s<g;s++)if(isFinite(L[h][s]))for(let d=1;d<=8;d++){
 const a=d*(9-d)/2,k=h+a;if(k>H)continue;
 const t=s+d**3,q=Math.floor(t/g),z=t%g;
 L[k][z]=Math.min(L[k][z],L[h][s]+q);
 R[k][z]=Math.min(R[k][z],R[h][s]+1-q);
}
let slope=0,ic=0,parts=[];
for(let h=0;h<=H;h++){
 let live=0,c=0;
 for(let s=0;s<g;s++)if(isFinite(L[h][s])){live++;c+=L[h][s]+R[h][s];}
 const a=g-live,b=g-live-g+1-Math.ceil(217*h/4)-Math.ceil(h/4)+c;
 const b2=1-Math.ceil(217*h/4)-Math.ceil(h/4)-live+c;
 if(b!==b2)throw Error("constant");
 slope+=a;ic+=b; if([0,1,4,72].includes(h))parts.push([h,a,b]);
}
assert.equal(slope,34399);assert.equal(ic,-12585);console.log({slope,ic,parts});
