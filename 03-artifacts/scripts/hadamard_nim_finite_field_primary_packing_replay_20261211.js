'use strict';
const assert=require('node:assert/strict');
let best=Infinity,replay=[];
for(let k=0;k<=16;k++){
 const a=1+3*k,b=Math.ceil((16-k)/2);
 replay.push(Math.max(a,b));
 best=Math.min(best,Math.max(a,b));
}
assert.equal(best,7);
assert.equal(replay[2],7);
assert.equal(2*Math.ceil(9/(4-1)),6);
const q=2;
function isIrred(c,d){
 for(let k=1;k<=Math.floor(d/2);k++)for(let b=(1<<k)|1;b<1<<(k+1);b+=2){
  let r=c;for(let i=d;i>=k;i--)if(r>>i&1)r^=b<<(i-k);
  if(r===0)return false;
 }
 return true;
}
for(const [d,expected] of [[1,1],[2,1],[3,2]]){let count=0;for(let f=(1<<d)|1;f<1<<(d+1);f+=2)count+=+isIrred(f,d);assert.equal(count,expected);}
console.log('finite-field bin capacities and two exact optimal packings');
