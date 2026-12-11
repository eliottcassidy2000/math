'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,m)=>((a%m)+m)%m;
const prod=a=>a.reduce((n,p)=>n*p,1);
const ps=[121,19,29],d=prod(ps);
const roots=ps.map(p=>Array.from({length:p},(_,i)=>i).filter(i=>mod(i*i-i-1,p)===0));
const phases=Array.from({length:8},(_,bits)=>{
 let s=0;
 for(let j=0;j<3;j++){
  const p=ps[j],Q=d/p;let inv=1;while(mod(Q*inv,p)!==1)inv++;
  s+=roots[j][bits>>j&1]*Q*inv;
 }
 return mod(s,d);
});
function refine(gs){
 let B=[d];
 for(const g of gs)B=B.flatMap(b=>{const k=gcd(b,g);return [k,b/k].filter(n=>n>1)});
 return B.sort((a,b)=>a-b);
}
let success=0;
for(const a of phases)for(const b of phases)for(const c of phases){
 const x=refine([gcd(d,Math.abs(a-b)),gcd(d,Math.abs(a-c))]);
 const y=refine([gcd(d,Math.abs(a-b)),gcd(d,Math.abs(a-c)),gcd(d,Math.abs(b-c))]);
 assert.deepEqual(x,y);
 success+=+(x.length===3);
}
assert.equal(success,192);
const K4=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const cuts=Array.from({length:8},(_,n)=>K4.reduce((s,[i,j],a)=>s|(((n>>i ^ n>>j)&1)<<a),0));
const bits=x=>x.toString(2).replace(/0/g,'').length;
for (const cut of cuts) for(let e=0;e<6;e++){
 const s=cut^(1<<e), C=cuts.filter(c=>bits(c^s)<=1);
 assert.deepEqual(C,[cut]);
}
console.log('all 512 physical phase triples, and 48 one-fault K4 syndromes');
