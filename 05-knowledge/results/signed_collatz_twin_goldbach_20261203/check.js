"use strict";
const assert=require("node:assert/strict");
const N=10_000_000, O=new Uint8Array(N+1);
for(let p=2;p<=N;p++) if(O[p]===0)
 for(let q=p;q<=N;q*=p){for(let a=q;a<=N;a+=q)++O[a];if(q>N/p)break;}
const Z=Math.floor((N-1)/6);
const K=[],C=[],bK=new Uint8Array(Z+1),bC=new Uint8Array(Z+1);
const hits=Array.from({length:4},()=>[0,0,0,0]);
const first=Array.from({length:4},()=>[0,0,0,0]);
for(let k=1;k<=Z;k++){
 let l=O[6*k-1],r=O[6*k+1];
 if(l>2||r>2)continue;
 const j=2*(l-1)+r-1;
 if(!first[k%4][j])first[k%4][j]=k;
 hits[k%4][j]++;
 if(l===1){C.push(k);bC[k]=1;if(r===1){K.push(k);bK[k]=1;}}
}
function scan(xs,bit){
 const holes=[];
 for(let m=2;m<=Z;m++){
   let i=0;
   while(xs[i]*2<=m&&!bit[m-xs[i]])i++;
   if(xs[i]*2>m)holes.push(m);
 }
 return holes;
}
assert.deepEqual(first,[[12,4,16,20],[1,9,13,69],[2,14,6,34],[3,15,11,31]]);
const holes=scan(K,bK), soft=scan(C,bC);
assert.deepEqual(holes,[16,67,86,131,151,186,191,211,226,541,701]);
assert.deepEqual(soft,[]);
assert.equal(O[47],1);assert.equal(O[4157],1);assert.equal(O[49],2);assert.equal(O[4159],1);
console.log({Z,hits,first,holes,soft});
