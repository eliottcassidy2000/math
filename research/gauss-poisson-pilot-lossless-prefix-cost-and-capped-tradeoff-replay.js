'use strict';
const assert=require('node:assert/strict');
function huff(xs){xs=xs.slice();let t=0n;while(xs.length>1){xs.sort((a,b)=>a<b?-1:a>b?1:0);const x=xs.shift()+xs.shift();t+=x;xs.push(x);}return t;}
let n=0;
for(let q=2n;q<=20n;q++)for(let h=1n;h<q;h++){
 const w=[];let c=1n;
 for(let j=0n;j<=h;j++){w.push(c*(q-1n)**(h-j));c=c*(h-j)/(j+1n);}
 for(let a=1;a<=Number(h);a++){
 const z=w.slice(0,a).concat(w.slice(a).reduce((s,x)=>s+x,0n));
 assert.equal(huff(z),z.reduce((s,x,i)=>s+x*BigInt(Math.min(i+1,a)),0n));n++;
 }
 assert.equal(huff(w),q**h+h*q**(h-1n)-1n);
}
console.log(n+' capped and 190 full binomial Huffman costs pass over exact integers');