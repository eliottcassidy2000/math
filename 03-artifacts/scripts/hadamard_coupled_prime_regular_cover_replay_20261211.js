'use strict';
const assert=require('node:assert/strict');
const odds=[];
for(let q=0;q<16;q++)if((((q>>0&1)*(q>>2&1)+(q>>1&1)*(q>>3&1))&1)===1)odds.push(q);
assert.equal(odds.length,6);
function t(q){return q^( ((q&1)===0?1:0)<<2 );}
assert.equal(odds.filter(q=>t(q)!==q).length,2);
assert(odds.every(q=>odds.includes(t(q))&&t(t(q))===q));
const sp=q=>q**4*(q*q-1)*(q**4-1), G2=sp(2)*2**10, G3=2*sp(3),K2=64,K3=2;
assert.equal(G2,737280);
assert.equal(G3,103680);
assert.equal((G2/K2)*(G3/K3)/2,298598400);
assert.equal(30*((3**4-1)/(3-1)),1200);
console.log('six odd refinements, one transposition, exact joint cover degrees');
