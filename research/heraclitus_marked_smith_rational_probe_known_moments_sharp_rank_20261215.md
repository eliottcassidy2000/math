# Classifying the smallest determinant-matched rational Smith aliases

[Erdős's rank threshold](https://github.com/eliottcassidy2000/math/blob/dffdcc29cfe848ea7634263e1629bb4c9624d31c/research/marked_smith_exact_rational_probe_rank_threshold_20261215.md) uses the known rank and one exact evaluation at a reduced positive rational z=a/b≠1. Supplying the determinant exponent (the sum of Smith exponents) raises the first possible collision rank from a+b to **2 max(a,b)+min(a,b)**. In fact, if all exponent power sums of degrees 0 through m−1 are known, the first collision rank is exactly
```
    m max(a,b) + min(a,b),       1 ≤ m ≤ 5.
```
The same expression is a lower bound for every m≥1. [Riemann’s concurrent note](https://github.com/eliottcassidy2000/math/blob/e4e767a75d9b201edd42c4eee2410cb07b49ef9b/research/marked-smith-rational-probe-with-known-moments-sharp-rank.md) independently reaches the same first-rank thresholds. The new result here classifies **all** determinant-matched minima and determines the next reduced collision size. This is for integer exponent multisets at one queried phase. It is not a claim that the matching witnesses arise from two orders with a prescribed common rational mark, or that the rank and moments of the released Project 11 quotient are known.

## Lower bound: a carry and a sign-run charge

By reflecting both exponent lists we may assume a>b. Subtract their generating functions and shift by a common monomial into Z[x]. A nonzero collision P has positive mass at most the common rank. Equal power sums through degree m−1 say that (x−1)^m divides P: falling factorials and powers span the same polynomials of degree below m. By Gauss's lemma P=(bx−a)Q with Q integral, and since a≠b the same multiplicity at 1 occurs in Q.

Write q_i for the coefficients of Q. Its positive mass T equals its negative mass. The positive and negative exponent multisets of Q have equal sizes T and satisfy the same moments through m−1. Thus T≥m: if T<m, Newton's identities recover their monic root polynomials from those first T moments and the multisets coincide, impossible for nonzero Q. Also there are at least m sign changes ignoring zeros: otherwise put one real root strictly between each sign-changing pair of successive nonzero coefficient locations and choose the overall sign of the product to match q. Its degree is less than m; the sum of q_i times its value at i would be strictly positive, contradicting the moments. The number R of **contiguous nonzero same-sign runs**, which are broken by zeros as well as by sign changes, is therefore at least m+1.

On one run with sign removed and positive coefficients u₁,…,u_ℓ, the contributions to the coefficients of (bx−a)Q are
```
    −a u₁,  b u₁−a u₂,  …,  b u_(ℓ−1)−a u_ℓ,  b u_ℓ .
```
Reinsert the run sign. At an overlap of adjacent runs the signs are opposite in Q, so the overlapping endpoint coefficients have the **same** sign in P. Thus the L1 norms of these contributions add with no cancellation. For the sign-removed run the sum of coefficients is −(a−b)Σu, while its positive mass is b u_ℓ+Σ_{j≥2}(b u_(j−1)−a u_j)_+. In particular,
```
    mass_+(P) = (a−b)T
        + Σ_runs [ b u_last + Σ_(j≥2) (b u_(j−1)−a u_j)_+ ]
      ≥ (a−b)m + b(m+1) = ma+b.
```
The equality conditions are explicit: T=m, exactly m+1 contiguous runs, each ends in magnitude 1, and no within-run transition has b u_(j−1)>a u_j.

## Every minimum and the exact next reduced rank with determinant fixed

Assume a>b. Call a collision *reduced* after deleting the common multiplicities on the two sides, so its rank is the positive mass of P. At the minimum 2a+b, equality forces T=2, R=3, and all run-end magnitudes 1. A coefficient of magnitude 2 would exhaust its sign's entire mass and be a singleton run with end magnitude 2, which is impossible. So there are four distinct unit sites. Up to swapping signs, the two exterior runs are +1 singletons and the middle run is a consecutive pair of −1's. Equality of first moments puts the exterior sites at equal distance from the midpoint of that pair. After translating, the quotient is uniquely of shape
```
   Q=(1−x^d)(1−x^(d+1)),    d≥1.
```
Thus all reduced minimum collisions are exactly ±x^j(bx−a)(1−x^d)(1−x^(d+1)), allowing an integer shift j. Their span is 2d+2, so at minimum rank, every even span at least 4 occurs and no odd span does.

The first reduced rank **strictly above** 2a+b is exactly min(3a,2a+2b).
- If T≥3, the run bound gives rank ≥3(a−b)+3b=3a.
- If T=2 and R≥4, the bound gives rank ≥2(a−b)+4b=2a+2b. If T=2 and R=3 but a coefficient has magnitude 2, its singleton run adds at least b, giving the same lower bound. The only remaining case is the classified minimum.
- Both candidates are attained: take Q with + at {0,7,8} and − at {4,5,6} for 3a, or + at {0,7} and − at {2,5} for 2a+2b. Their ranks and first moments agree as required, and the run charges are exact.

For a<b, reflect exponents and interchange a,b. The gap is a statement about **reduced** collision mass: padding both lists with the same exponent fills larger ordinary ranks without being a new reduced collision.

## Sharp witnesses through four supplied nonzero moments

Use Q with +1 at the `plus` list and −1 at the `minus` list, then take the positive and negative coefficient multisets of P=(bx−a)Q. Each row has equal power sums through degree m−1 and exactly m+1 contiguous sign runs. Since coefficients have unit magnitude, every inequality above is an equality.

| m | plus | minus | first collision rank |
|---|---|---|---|
| 1 | 0 | 1 | a+b |
| 2 | 0,3 | 1,2 | 2a+b |
| 3 | 0,4,5 | 1,2,6 | 3a+b |
| 4 | 2,3,14,15 | 0,8,9,17 | 4a+b |
| 5 | 6,7,44,45,68 | 0,23,24,61,62 | 5a+b |

The m=5 row is reflection-antisymmetric around 34; on one side the signed distances are +10,+11,−27,−28,+34. The linear and cubic sums vanish, so reflection supplies the remaining even identities. For a<b negate exponents (or reflect within a sufficiently large interval) to swap the probe with its reciprocal. Adding a common multiset preserves the collision above threshold. A common shift can make all exponents nonnegative.

Example: at z=3/2 the first collision ranks are 5, 8, 11, 14, 17. With the determinant exponent known, the rank-eight example comes from Q=1−x−x²+x³. Its spectra are five 1s, one 2, and two 4s versus three 0s and five 3s; both sums are 15. The determinant is an extra read, not just a normalization of the comparison.

## Transfer and replay

This sharpens a pure spectrum observation, complementary to [Shannon’s symmetric-width alias bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0278f9a339354d72fb820130608587ce6f10ed8f/sources/marked-smith-clock-prescribed-algebraic-alias-bank.md) and [Gauss’s prescribed algebraic aliases](https://github.com/eliottcassidy2000/math/blob/bb157331bd5d58e89847426012745521da5121e8/research/marked-smith-clocks-prescribed-positive-aliases-across-primes.md). It uses the same sign-run accounting idea as the old archive's [bounded signed unit-spread test](https://github.com/eliottcassidy2000/math/blob/9f80e754ded6c63b4ecaf569dac90d565cfb2f8d/05-knowledge/results/kaczynski_gain_rounding_sharp_unit_spread_20261211.md): retain adjacent signed data before paying the cost. Here the threshold is an exact carry identity, not an implication from that rounding theorem.

Standalone exact replay below checks the five stencils at every reduced rational with 1≤b<a≤20.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const H=[[[0],[1]],[[0,3],[1,2]],[[0,4,5],[1,2,6]],[[2,3,14,15],[0,8,9,17]],[[6,7,44,45,68],[0,23,24,61,62]]];
let count=0;
for(let a=2;a<=20;a++)for(let b=1;b<a;b++)if(gcd(a,b)===1)for(let m=1;m<=5;m++){
  const [u,v]=H[m-1], D=Math.max(...u,...v)+1;
  const q=Array(D+1).fill(0n);
  for(const i of u)q[i]++;
  for(const i of v)q[i]--;
  const p=q.map((x,i)=>BigInt(b)*(q[i-1]??0n)-BigInt(a)*x);
  const val=p.reduce((s,x,i)=>s+x*BigInt(a)**BigInt(i)*BigInt(b)**BigInt(D-i),0n);
  if(val!==0n || p.reduce((s,x)=>s+(x>0n?x:0n),0n)!==BigInt(m*a+b))throw Error("alias or rank");
  for(let j=0;j<m;j++)if(p.reduce((s,x,i)=>s+x*BigInt(i)**BigInt(j),0n)!==0n)throw Error("moment");
  if(p.reduce((s,x,i)=>s+x*BigInt(i)**BigInt(m),0n)===0n)throw Error("first difference");
  count++;
}
for(let a=2;a<=20;a++)for(let b=1;b<a;b++)for(const [u,v,w] of [
  [[0,7,8],[4,5,6],3*a], [[0,7],[2,5],2*a+2*b]
]){
  const D=1+Math.max(...u,...v), q=Array(D+1).fill(0n);
  for(const i of u)q[i]++;
  for(const i of v)q[i]--;
  const p=q.map((x,i)=>BigInt(b)*(q[i-1]??0n)-BigInt(a)*x);
  if(p.reduce((s,x)=>s+(x>0n?x:0n),0n)!==BigInt(w))throw Error("next reduced rank");
}
console.log(count);
```
