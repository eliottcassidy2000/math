# A Pell ladder preserves the divisor prime exchange but not complementation

Continue the [p²qr chart on a marked Petersen](https://github.com/eliottcassidy2000/math/blob/1ef4ca87d3bee700f9dc27c9a78c1dad0af49f81/research/gauss-nine-clock-conditional-five-seams-divisor-involutions.md). Let N=p^k q r with distinct primes and k≥1. Its proper divisors form a set of size 4k+2. Prime exchange Q:q↔r fixes 2k of them, whereas the divisor complement C has no fixed divisors. Ask for a bijection to the duads of m symbols which makes Q a symbol involution. Treat C separately unless explicitly specified.

**Criterion.** Such a Q-chart exists iff there are integers m≥5 and s∈[0,m], s≡m (mod 2), with
```
binom(m,2)=4k+2,        (2m−3)²−2[2(s−1)]²=17.
```
Here s is the number of fixed *symbols*. In particular there are infinitely many charts for k other than 2. The initial arithmetic solutions allowing m=4 as a set chart are (m,k)=(4,1),(5,2),(13,19),(20,47),(68,569),(109,1471),… . For m≥5 these are graph charts on KG(m,2). Only the exponent-2 member among them satisfies F=U+S.

**Proof.** A symbol involution with s fixed symbols and t=(m−s)/2 swapped pairs fixes binom(s,2)+t duads: either two singleton symbols or one of the swapped pairs. The two involutions on equally sized finite sets are isomorphic iff their numbers of fixed points agree. Enforce binom(s,2)+t=2k and eliminate k. The displayed equation follows. For an infinite branch start at (x,y)=(7,4) with x=2m−3,y=2(s−1); repeatedly multiply x+y√2 by (3+2√2)^8. The multiplication is the identity on coefficients modulo 16 (check eight steps under (x,y)↦(3x+4y,2x+3y)). Consequently m≡5 mod8 and s≡3 mod8 survive, giving the size divisibility and parity condition. Positivity and y<x for all positive increasing solutions on this branch yield 0<s≤m. The exact F=U+S defect is 4(k−2) from the [earlier divisor classification](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md); the Q symmetry survives long after the count equality fails.

## A growing complement obstruction

For m≥5 every automorphism of KG(m,2) comes from S_m: the maximum independent sets are the size-(m−1) stars, since an intersecting family of duads of size at least four has a common symbol. Their pairwise singleton intersections identify every vertex. Every involution of the resulting graph fixes at least floor(m/2) duads, by minimizing binom(s,2)+(m−s)/2 over s of the right parity. In a cardinality-matching chart m≡4 or 5 mod 8, this number is even. Since C is fixed-point-free, no graph involution agrees with it on more than binom(m,2)−floor(m/2) labels. If one only asks to approximate C, this upper bound is attained: pair the fixed vertices of an involution of minimum fixed count, and conjugate the resulting fixed-point-free permutation to C. This optimal C chart need not simultaneously keep Q. The Petersen instance has a simultaneous optimal Q and C chart as shown in the cited note. A Pell condition therefore preserves the q/r mark, but it does not remove the separate complement defect.

The point is an exact infinitude in the abstract divisor symmetry, not an infinitude of new solutions of F=U+S, perfect numbers, or Fermat primes.

```js
const assert=require('node:assert/strict');let x=7n,y=4n;
for(let k=0;k<25;k++){const m=(x+3n)/2n,s=y/2n+1n,t=(m-s)/2n,F=m*(m-1n)/2n;
assert.equal(x*x-2n*y*y,17n);assert.equal(F%4n,2n);assert.equal(s*(s-1n)/2n+t,(F-2n)/2n);assert(s>=0n&&s<=m);
for(let j=0;j<8;j++)[x,y]=[3n*x+4n*y,2n*x+3n*y];}console.log('25 exact Pell charts');
```
