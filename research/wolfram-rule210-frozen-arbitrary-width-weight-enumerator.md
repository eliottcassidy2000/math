# Exact run enumerator at arbitrary width in the frozen Rule 210 carrier

The [six-run staircase](https://github.com/eliottcassidy2000/math/blob/594886bbd7bc7d7a50ddd8fe5abca4c0d0825626/research/euler-rule210-six-run-frozen-carrier-width.md) sits inside an exact finite recursion for **every run count, inverse depth and width** in the same frozen-block lane. Here the polynomial has as many nonzero terms as runs and must be divisible by (1+X)^d. A normalized degree-D polynomial has minimum physical span 2D+1 by using a one-cell frozen block. No claim is made about Rule 210 targets outside this lane.

## One recursion, with arbitrary position weights

For coefficient position i use two weights (a_i,b_i) for its two possible bits, and sum products of those weights over the allowed polynomials at depth d. Pad the position list to N=2^k. Giving a padded position (1,0) forbids a nonzero coefficient there, so any contiguous or punctured width is allowed. Giving position zero (0,z) requires translation-normalized support. Ordinary positions have weights (1,z), so the coefficient of z^r counts r-run words.

Split a polynomial as A+X^T B with T=N/2. If d>=T, divisibility by 1+X^T forces A=B, and the remaining constraint on B is depth d−T. Thus at each paired position replace the weights by

    (a_i a_(i+T), b_i b_(i+T)).

If d<T, reduction modulo (1+X)^d sends X^T to 1. So the depth constraint is on C=A+B, and the two possible assignments to (A_i,B_i) for each bit of C give

    (a_i a_(i+T)+b_i b_(i+T), a_i b_(i+T)+b_i a_(i+T)).

Repeat to half the length. At depth zero all remaining positions are independent; if depth reaches the current length, only the zero polynomial is allowed. The recursion uses no width search over precursor rows. Testing whether the z^r coefficient is nonzero and binary-searching the allowed width gives the exact shortest span for that r. For even r a finite upper bound is obtained by multiplying an r/2-term solid polynomial by 1+X^T with T a power of two at least max(d,r/2).

## Closed support law at dyadic width

For all N positions available and d<N, without requiring position zero, the possible term counts are exactly the multiples of

    N / 2^floor(log2(N−d))

from zero through N. Each branch with d>=T duplicates the surviving polynomial and doubles its weight, while N−d stays invariant. At the first lower-depth branch with d>0, all weights are even by evaluation at X=1, and *every* even weight is possible by taking C=0 and choosing B of any weight. At d=0 every weight is possible. This proves the law, including the endpoint cases. For d>=N only zero survives.

As an example, the shortest **eight-run** spans at depths 8–11 are all 23. At depths 12,13,14,15 they are 27,27,29,39. This is a finite-input result for the parity-preserving carrier, not evidence about stationary Rule 30 or prime gaps.

## Replay

The weighted calculation agrees with independent exhaustive Taylor-coefficient tests at every width through 15 (135 width/depth comparisons). The replay also computes the eight-run spans through depth 32.
```js
function count(L,d,R,force=true){
 const N=2**Math.ceil(Math.log2(L));
 const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,j)=>(a[j]??0n)+(b[j]??0n));
 const mul=(a,b)=>{
  const z=Array(Math.min(R+1,a.length+b.length-1)).fill(0n);
  for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length&&i+j<z.length;j++)z[i+j]+=a[i]*b[j];
  return z;
 };
 function rec(P,d){
  const n=P.length;
  if(!d)return P.map(([a,b])=>add(a,b)).reduce(mul,[1n]);
  if(d>=n)return P.map(([a])=>a).reduce(mul,[1n]);
  const t=n/2,Q=[];
  for(let i=0;i<t;i++){
   const [a,b]=P[i],[c,e]=P[i+t],eq=add(mul(a,c),mul(b,e));
   Q.push(d>=t?[mul(a,c),mul(b,e)]:[eq,add(mul(a,e),mul(b,c))]);
  }
  return rec(Q,d>=t?d-t:d);
 }
 const P=Array.from({length:N},(_,i)=>i>=L?[[1n],[0n]]:i===0&&force?[[0n],[0n,1n]]:[[1n],[0n,1n]]);
 return rec(P,d);
}
function brute(L){
 const out=Array.from({length:L+1},()=>Array(L+1).fill(0n)), transforms=[];
 for(let i=0;i<L;i++){
  let mask=0;for(let a=i;;a=(a-1)&i){mask^=1<<a;if(!a)break;}transforms.push(mask);
 }
 for(let x=1;x<1<<L;x+=2){
  let t=0,p=0;for(let j=0;j<L;j++)if((x>>j)&1){t^=transforms[j];p++;}
  for(let d=0;d<=31-Math.clz32(t&-t);d++)out[d][p]++;
 }
 return out;
}
let checks=0;
for(let L=1;L<=15;L++){
 const B=brute(L);
 for(let d=0;d<=L;d++){
  const a=count(L,d,L);
  for(let j=0;j<=L;j++)if((a[j]??0n)!==B[d][j])throw [L,d,j];
  checks++;
 }
}
function shortest(d,r){
 let lo=r-1,hi=2**Math.ceil(Math.log2(Math.max(d,r/2)))+r/2;
 while(hi-lo>1){let L=(hi+lo)>>1;if(count(L,d,r)[r])hi=L;else lo=L;}
 return 2*hi-1;
}
console.log({checks,eight:Array.from({length:32},(_,i)=>shortest(i+1,8))});

```
