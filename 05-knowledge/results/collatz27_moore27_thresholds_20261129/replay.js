"use strict";
const assert=require("node:assert/strict");
const T=n=>n%2n===0n?n/2n:(3n*n+1n)/2n;
function standard(n){
 let x=n,s=0,peak=n,drop;
 while(x!==1n){
  x=x%2n===0n?x/2n:3n*x+1n;
  s++;if(x>peak)peak=x;if(drop===undefined&&x<n)drop=s;
 }
 return {s,peak,drop};
}
assert.deepEqual(standard(27n),{s:111,peak:9232n,drop:96});
let preMax=0;for(let n=1n;n<27n;n++)preMax=Math.max(preMax,standard(n).s);
assert.equal(preMax,23);
const counts={};
for(let q=0;q<16;q++){
 const n=27n+(BigInt(q)<<58n);let x=n,a=1n,out=null;
 for(let j=1;j<=62;j++){
  if(x%2n)a*=3n;
  x=T(x);
  // For all larger representatives in this dyadic class,
  // the sign of x-n stays the same if its slope has the same sign.
  if(x<n){assert.equal(a<(1n<<BigInt(j)),true);out=j;break;}
  assert.equal(a>=(1n<<BigInt(j)),true);
 }
 const k=out===null?"later":String(out);
 (counts[k]??=[]).push(q);
}
assert.deepEqual(counts,{"59":[0,2,4,6,8,10,12,14],"61":[5,13],"62":[1,7],"later":[3,9,11,15]});
for(let k=1n;k<=128n;k++){
 let x=(1n<<k)-1n;
 for(let j=0n;j<k;j++){assert.equal(x%2n,1n);x=T(x);}
 assert.equal(x,3n**k-1n);
}
console.log(counts);
