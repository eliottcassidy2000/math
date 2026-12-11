'use strict';
const assert=require('node:assert/strict');
const gcd=(a,b)=>b?gcd(b,a%b):a;
function fast(n,N,transport){
 const E=transport.concat([[0,n-1,N]],Array.from({length:n-1},(_,i)=>[i+1,i,1]));
 let D=Array(n).fill(0);D[0]=1;
 for(let k=1;k<n;k++){
   const next=D.slice();
   for(const [j,i,a] of E)next[i]=gcd(next[i],D[j]*a);
   D=next;
 }
 return D;
}
function brute(n,N,E){
 const divisors=Array.from({length:N},(_,i)=>i+1).filter(a=>N%a===0);
 let top=Array(n).fill(1);
 function scan(d){
  if(d.length<n){for(const a of divisors)if(a%d[d.length-1]===0)scan(d.concat(a));return;}
  if(E.every(([j,i,a])=>(a*d[j])%d[i]===0))top=top.map((x,i)=>x*d[i]/gcd(x,d[i]));
 }
 scan([1]);
 return top;
}
assert.deepEqual(fast(4,36,[[0,1,2],[1,3,2],[0,2,3],[2,3,3]]),[1,1,1,1]);
let m=1;function rnd(x){m=(1664525*m+1013904223)>>>0;return m%x;}
for(let i=0;i<700;i++){
 const n=2+rnd(4),N=[6,12,24,36,60,72,84,120,180,360][rnd(10)];
 const E=Array.from({length:rnd(11)},()=>[rnd(n),rnd(n),1+rnd(17)]);
 assert.deepEqual(fast(n,N,E),brute(n,N,E));
}
console.log('700 exact divisor-chain comparisons and coprime path example');
