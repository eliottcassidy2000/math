# Exact linear-time uncropped rank even when the prime-2 ribbon skips bands

The [global carry bound](https://github.com/eliottcassidy2000/math/blob/6ef3479a8d3d07d56a1ca1e4ac2b52bb4900b0d8/research/gilbreath-prime2-single-global-dyadic-carry-charge.md) is exact without depth holes. With arbitrary holes and the same chronological constraint, its **optimal consecutive partition bound is also exact** before cropping. A stack computes it in linear time, without the quadratic partition DP or constructing Pascal rows.

## Proof

A single cell (s,d) spans the full envelope U(s,m,D) = x^m (1+x)^s times the polynomials of degree at most D−m−s, with m=d−s−1 and D=d. Here integer orders and rational functions accommodate negative s. The degree is the order of growth at infinity. In any full envelope its nonzero elements have leading degrees in [m+s,D].

For two consecutive full envelopes A and B from disjoint sublists, with s_A≤s_B and D_A≤D_B, the containing envelope uses (s_A,min(m_A,m_B),D_B). Their intersection uses (s_B,max(m_A,m_B),D_A), interpreted as zero if its degree bound is negative. This follows by taking the maximum of the orders at the two distinct finite points and the tighter bound at infinity. Subtract dimensions to get the exact codimension of A+B in the containing envelope:

    max(0, max(m_A,m_B)+s_B−D_A−1).

So replace the last two stack envelopes by the containing envelope exactly when max(m_A,m_B)+s_B≤D_A+1. Repeat after every insertion, until all consecutive pairs on the stack fail this test. Each merge preserves the actual space and is charged to a pop.

The physical condition 0≤Δc≤ΔE implies m_B≥m_A−1 for any such consecutive sublists: for any later cell, s−d exceeds its value at any earlier cell by at most one. Consequently every nonmerged pair in the final stack satisfies m_B+s_B>D_A (even if m_B=m_A−1). Its blocks have disjoint possible leading-degree intervals and hence are an internal direct sum. Summing their dimensions is exact. The stack partition attains the optimal envelope sum because every partition's sum upper-bounds rank. This argument works over any coefficient field for these polynomial generators.

## A ribbon with 1,309 omitted depth bands

Set Q=16,384, retain d=0 and d=3i−1,3i for 1≤i≤1309. At each retained d take E=dQ plus 1 if d is a positive multiple of 3, and c=E+Q−1. This is interpolable by (ΔE,Δc)=(1,1). Contiguous-band blocks separately cost 2+4·1309=5,238. The stack joins them into one envelope, exactly 3,930 before cropping. So this pattern fails the original anchored 3,933-direction bound, even though it is not contiguous and its separate run budget passes. This says nothing about whether the primes force or avoid these addresses. Actual cropped ranks may be smaller; the optimal uncropped rank does not claim exactness after cropping.

The transferable rule is to track orders at the two named finite points *and* at infinity, rather than only the dimensions of the blocks. This is a polynomial model of a marked gluing operation, not an arithmetic comparison map.

## Replay (JavaScript)

```js
function merge(c){let S=[];for(const [s,d] of c){let B={s,m:d-s-1,D:d};while(S.length){const A=S.at(-1);if(Math.max(A.m,B.m)+B.s>A.D+1)break;S.pop();B={s:A.s,m:Math.min(A.m,B.m),D:B.D};}S.push(B);}for(let i=1;i<S.length;i++)if(S[i].m+S[i].s<=S[i-1].D)throw Error("overlap");return S.reduce((u,b)=>u+b.D-b.m-b.s+1,0)}
function calc(c){
const C=c.map(([s,d])=>[s,d,d-s-1]);const dp=[0];for(let i=1;i<=C.length;i++){let b=Infinity,m=Infinity;for(let j=i-1;j>=0;j--){m=Math.min(m,C[j][2]);b=Math.min(b,dp[j]+C[i-1][1]-m-C[j][0]+1)}dp.push(b)}
let basis=[],m=Math.min(...C.map(x=>x[2]));for(const [s,d,l] of C){let b=1n;for(let i=0;i<s;i++)b^=b<<1n;for(let v of [b<<BigInt(l-m),b<<BigInt(l-m+1)])while(v){let p=v.toString(2).length-1;if(basis[p])v^=basis[p];else {basis[p]=v;break}}}return [dp.at(-1),basis.filter(Boolean).length]}
let seed=13813;
function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n}
for(let t=0;t<50000;t++){
  let E=rng(12),c=rng(12)-8,A=[],N=3+rng(25);
  for(let i=0;i<N;i++){
    let z=[c>>2,E>>2];
    if(z.join()!==A.at(-1)?.join()) A.push(z);
    let h=1+rng(17); E+=h; c+=rng(h+1);
  }
  let [b,r]=calc(A.map(([s,d])=>[s-A[0][0],d]));
  if(merge(A)!==r||r!==b)throw Error(JSON.stringify(A));
}
const fixture=[[0,0]];
for(let i=1;i<=1309;i++)fixture.push([3*i-1,3*i-1],[3*i+1,3*i]);
if(merge(fixture)!==3930)throw Error("large fixture");
```
