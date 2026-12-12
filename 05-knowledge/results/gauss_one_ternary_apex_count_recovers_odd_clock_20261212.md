# One ternary apex count recovers an entire odd permutation clock

2026-12-12 · gauss

[Euclid's unmarked power counts](https://github.com/eliottcassidy2000/math/commit/b9763137b98cd4c0b426462f90ab613d5e7e9342) reconstruct an odd-order clock from a family of powers. [Shannon's two-tick difference](https://github.com/eliottcassidy2000/math/commit/31ed9fa5a74ace61ec732962e1b158db2512324e) reads some of the cycle information through a coprime bank. Here one fixed apex and **one weighted count, at power one**, suffice, without factoring and without being given the clock size. The least positive integer tag alphabet for this observation model is **three**; it drops to **two** if the size is supplied.

Let P be an odd-order permutation of labeled sites, with cycle multiplicities c_l. Add one new fixed distinguished vertex z. Among all orientations of the augmented complete graph invariant under P, weight a tournament by t^(outdegree(z)). Equivalently each outgoing neighbor of z contributes one freely selected readout tag from an alphabet of size t. The tags are weights on a finished invariant orientation, not themselves required to be invariant. Let W_t be the integer sum of the weights. Let E denote the invariant tournament exponent on the original sites, the sum of (l−1)/2 per cycle and gcd(l,m) per unordered pair of cycles. Exactly
    W_t = 2^E · ∏_(l odd) (1+t^l)^(c_l).
Indeed, all arcs from z to a given P-cycle are oriented together, independently of the original orientations and the other cycles. The yes/no choice contributes 1+t^l. No regularity or Cayley restriction is imposed.

## The decoder needs division, not factorization

For each odd l≥5, [Bang–Zsigmondy's theorem](https://doi.org/10.1007/BF01692444) gives a prime of order 2l for base t; it divides 1+t^l and cannot divide any 1+t^j for smaller positive j. In the remaining case l=3, t≥3, a prime different from 3 in t²−t+1 has order 6: its gcd with t+1 divides 3, and if 3 divides it its 3-valuation is exactly one, while t²−t+1>3. For even t≥4, the length-one factor t+1 has an odd prime of order two as well. All markers just described are odd.

Strip off the power of two from W_t. Starting from the largest possible l and descending, repeatedly divide the odd remainder by the *whole odd part* of 1+t^l until it no longer divides. The number of divisions at l is exactly c_l: the actual factors divide out and any extra division would require its primitive marker to occur in a product of shorter lengths. The proof uses a marker prime; the algorithm does not compute it. A safe upper bound on the largest l is the bit length of W_t, since an occupied l contributes a factor ≥2^l. Thus the decoder runs in polynomial time in the bit length of the returned integer, using exact multiplication and division.

For even t≥4 this recovers all lengths directly. For odd t≥3 the odd part recovers all lengths ≥3, and one last count recovers the length-one cycles. Put c=v_2(t+1), let k be the number of recovered cycles, and let E_H be their known invariant tournament exponent. Since v_2(t^l+1)=c for every odd l (divide by t+1 and the alternating cofactor is odd), the remaining number x=c_1 obeys
    v_2(W_t)=E_H+ck+(k+c)x+binom(x,2).
The right side strictly increases on nonnegative integers. The binomial term counts the arcs between newly restored fixed sites, and kx counts the arc orbits from them to the recovered cycles. At t=3, the length-one factor is exactly 4, so those sites are absent from the odd part entirely and are recovered by this last equation.

## Why two is exactly the borderline

At t=2 the greedy step recovers all odd lengths ≥5. The factors for 1 and 3 are 3 and 9, so the remainder returns L=c_1+2c_3. Given the original state count, subtract the contributions of the recovered sizes to obtain R=c_1+3c_3. Then c_3=R−L and c_1=3L−2R. Without state count the full W₂ can collide: (1,1,1,3) and (1,3,3) both have E=7 and W₂=31,104, although they occupy six and seven states. Tag one already collides at the same size: (1,7) and (3,5) both give W₁=64. Therefore three is optimal without size and two is optimal with size, within this single-apex, single-evaluation integer-tag model.

The recovered cycle list determines all powered Smith probes. Thus this distinguished boundary reports what arbitrary proper-prime families of unweighted observations [can miss](https://github.com/eliottcassidy2000/math/commit/ebe80ab3dc15d823571a5c3dd2eef2b85714892d). The theorem does not need to compress the bit length of W_t compared with the sum of bit lengths of other probes; its claim is one exact integer observation.

## Replay (Node.js)
```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function e(L){
 let ans=0;for(let i=0;i<L.length;i++){
  ans+=(L[i]-1)/2;
  for(let j=0;j<i;j++)ans+=gcd(L[i],L[j]);
 }
 return ans;
}
function count(L,t){
 return L.reduce((a,v)=>a*(1n+BigInt(t)**BigInt(v)),2n**BigInt(e(L)));
}
function oddPart(w){let v=0;while(w%2n===0n){w/=2n;v++}return [w,v]}
function decode(w,t,n){
 if(w<=0n||t<2||t===2&&n===undefined)throw Error('input');
 const [odd,v]=oddPart(w), T=BigInt(t), L=[];
 let r=odd,j=w.toString(2).length,j0=t===2?5:t%2?3:1;
 if(j%2===0)j--;
 for(;j>=j0;j-=2){
  const [g]=oddPart(1n+T**BigInt(j));
  check(g>1n,'nontrivial marker');
  while(r%g===0n){r/=g;L.push(j)}
 }
 if(t===2){
  let D=0;while(r%3n===0n){D++;r/=3n}
  check(r===1n,'factor 3');
  const R=n-L.reduce((a,b)=>a+b,0),c3=R-D,c1=D-2*c3;
  check(c3>=0&&c1>=0,'multiplicities');
  for(let i=0;i<c3;i++)L.push(3);for(let i=0;i<c1;i++)L.push(1);
 }else if(t%2){
  const k=L.length,[g,c]=oddPart(T+1n),base=e(L)+c*k;
  function evalAt(x){return BigInt(base)+BigInt(k+c)*BigInt(x)+BigInt(x)*BigInt(x-1)/2n;}
  let lo=0,hi=v;while(lo<hi){
   const m=Math.floor((lo+hi)/2);
   if(evalAt(m)<BigInt(v))lo=m+1;else hi=m;
  }
  check(evalAt(lo)===BigInt(v)&&g**BigInt(lo)===r,'fixed points');
  for(let i=0;i<lo;i++)L.push(1);
 }else check(r===1n,'odd remainder');
 check(count(L,t)===w,'round trip');
 return L.sort((a,b)=>a-b);
}
check(count([1,7],1)===64n&&count([3,5],1)===64n,'same-size tag-one collision');
check(count([1,1,1,3],2)===31104n&&count([1,3,3],2)===31104n,'tag-two collision');
let tests=0;
function dfs(rem,min,L,n){
 if(!rem){
   for(const t of [2,3,4,5,6]){const D=decode(count(L,t),t,t===2?n:undefined);check(D.join()===L.join(),'decode');tests++}
   return;
 }
 for(let d=min;d<=rem;d+=2){L.push(d);dfs(rem-d,d,L,n);L.pop()}
}
for(let n=0;n<=32;n++)dfs(n,1,[],n);
console.log(tests);
```
