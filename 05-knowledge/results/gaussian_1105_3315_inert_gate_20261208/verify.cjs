'use strict';
const a=require('node:assert/strict');
const norm=n=>{for(let x=0;x*x<=n;x++)if(Number.isInteger(Math.sqrt(n-x*x)))return true;return false;};
const n=1105,P=[5,13,17], tab=[];
for(let m=0;m<8;m++){
 const Q=P.filter((p,i)=>m>>i&1),valid=k=>k>0&&!norm(k)&&Q.every(p=>k%p===0&&k%(p*p)!==0);
 for(let d=1;;d++){const v=[n-d,n+d].filter(valid);if(v.length){tab.push([Q,d,v]);break;}}
}
a.deepEqual(tab,[[[],1,[1104,1106]],[[5],5,[1110]],[[13],13,[1092,1118]],[[5,13],130,[1235]],[[17],17,[1122]],[[5,17],85,[1020,1190]],[[13,17],221,[1326]],[[5,13,17],2210,[3315]]]);
for(let k=1;k<=5;k++){
 const m=3**k,c=Array(m).fill(0),ship=Array(m).fill(0);
 for(let x=0;x<m;x++)for(let y=0;y<m;y++){
  const z=(x*x+y*y)%m;
  if(z%3){c[z]++; if(x%3===1&&y%3===(z%3===1?0:1))ship[z]++;}
 }
 for(let z=1;z<m;z++)if(z%3){a.equal(c[z],4*3**(k-1));a.equal(ship[z],3**(k-1));}
}
a.equal(17*33,561); a.equal(17*65,1105); a.equal(1105-561,2*17*16);
a.equal(33**2+544**2,545**2);
let h=1;
for(let k=0;k<=144;k++){a.equal((11*h+5)%1105===0,k%48===2);h=h*10%1105;}
console.log('Verified the mark-release table, local fourfold fibers, and the CRT offsets.');
