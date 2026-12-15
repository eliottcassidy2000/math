'use strict';
const assert=require('node:assert/strict');
const mod=(x,p)=>((x%p)+p)%p;
function inv(x,p){for(let j=1;j<p;j++)if(mod(j*x,p)===1)return j;throw Error('nonunit');}
const z=[1,2,4],f=q=>z.map(t=>mod(3*t+(q+1)*t*t,7));
assert.equal(f(4)[0],f(4)[2]);assert.equal(f(16)[1],f(16)[2]);
assert.equal(new Set(z.map((_,i)=>f(4)[i]+','+f(16)[i])).size,3);
let c=0;
for(let p=7;p<400;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
 for(let d=1;d<p;d++){
  const B=mod(-2*d*inv(3,p),p);
  assert.equal(mod(-(2*d+15*B)*inv(2880,p),p),mod(d*inv(360,p),p));
  if(p>=11){
   assert.equal(mod((2*d+63*B)*inv(181440,p),p),mod(-d*inv(4536,p),p));
   assert(mod(3*15*63*12*60*48,p)!==0);
  }c++;
 }
}
console.log(c+' coefficient cases and the three-branch ambiguity pass');