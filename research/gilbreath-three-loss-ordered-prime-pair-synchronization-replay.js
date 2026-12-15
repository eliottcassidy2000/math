'use strict';
const assert=require('node:assert/strict');
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
function inverse(a,p){for(let r=1;r<p;r++)if(a*r%p===1)return r;throw Error('zero');}
function cap(H,p){const a=(H+2)%p;if(!a)return Infinity;const r=inverse(a,p);return Math.max(r-2,p-1-r);}
for(const p of P)for(let h=0;h<p;h++)if((h+2)%p){
 let best=0;
 for(const inner of [2,2*(h+1)])for(let x=1;x<p;x++){
  let j=0,a=x;
  while((a+inner)%p&&(a+2*(h+2))%p){a=(a+2*(h+2))%p;j++;}
  best=Math.max(best,j);
 }
 assert.equal(cap(h,p),best);
}
const q=345744867421n,L=345744867380n,M=L/2n,C=361400000000n;
const W=P.slice(0,8).reduce((m,p)=>m*BigInt(p),1n);
const cost=(h,k)=>2n*L+2n*h*(M+(k===Infinity?0n:M/BigInt(k)));
const B=cost(C,Infinity);
assert.equal(B,124952195071823489734760n);
assert(cost(q,22)>B);assert(C<q*q);
function prime(n){if(n%2===0)return false;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return n>1;}
let total=0, primeCount=0, smallest=null;
for(let h=((q+2n+W-1n)/W)*W-2n;h<=C;h+=W){
 total++;
 if(!prime(Number(h)))continue;
 primeCount++;const k=Math.min(...P.map(p=>cap(Number(h),p)))+1,b=cost(h,k);
 assert(b>B);
 if(smallest===null||b<smallest)smallest=b;
}
assert.equal(total,140);assert.equal(primeCount,12);assert.equal(smallest,125353745164531569283970n);
console.log({total,primeCount,smallest:String(smallest),lower:String(B)});
