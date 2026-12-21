# Three linked spectral values have a sharp sixth-power margin

The [two-lane linked read](https://github.com/eliottcassidy2000/math/blob/0ef9613d99f5144400d3ac69afd0f73fcbd35e2c/research/gauss-riesel-two-linked-spectral-reads-stable-shear.md) extends to any fixed number d of marked lanes in a cyclic Cayley multigraph. Take symmetric generators ±a₁,…,±a_d. At frequency j let λ_r=2Σ_i cos(2πrja_i/n) for linked r=1,…,d. These **recover the unordered lane cosine multiset**. At a fixed clock order n, distinct multisets have maximum linked-read gap at least c_d n^−(2d). For d=3 this is sharp, even for prime-order clocks and pairwise distinct unit lanes.

## Recovery and a uniform lower bound

Write x_i=cos(2πja_i/n). The r-th scaled eigenvalue is Σ_i T_r(x_i), where T_r is the Chebyshev polynomial. The first d such sums determine the first d ordinary power sums by a triangular change of basis (leading coefficients are nonzero). Newton identities then determine the monic polynomial having all x_i as roots, counting multiplicities.

For stability compare two different lane multisets of size d. Cancel their common multiset **with multiplicities**, leaving two disjoint multisets of size e≤d. Their linked-read differences are unchanged, and the first e power sums differ by O_d(ε) if the original maximal read difference was ε. The Newton map therefore changes monic coefficients by O_d(ε), since all roots lie in [−1,1] and the coefficients and power sums range over bounded sets. At a surviving root on one side, evaluating the competing polynomial gives a nonzero product of e separations. The cosine grid at fixed n has separation Ω(n^−2), by the difference-of-cosines formula. Thus ε≥c_d n^−2e≥c_d n^−2d. Cancellation is needed when both spectra otherwise have the same support but with different repetition counts.

The same proof gives a general unknown-order comparison: if the two clock orders are ≤N and their cosine multisets differ, then ε≥c_d N^−3d. Their distinct arguments in [0,1/2] are reduced fractions of denominator ≤N, at distance at least N^−2, and the second sine factor in the cosine difference is Ω(N^−1), including near either boundary. We do not claim this unknown-order exponent is sharp. If the marked frequency and all lanes are units, each recovered fraction has denominator n, so equality recovers the order too. This is a multiple-read extension, not a replacement for the [exact single-read two-lane theorem](https://github.com/eliottcassidy2000/math/blob/deb54f8ff94c72c1a91a047614f9fa2359eebd30/research/hadamard-riesel-primitive-eigenvalue-recovers-unnamed-order.md).

## Equality through the quartic term, but not the sixth

Use the two three-lane sets
```
(1,9,10)    and    (5,6,11).
```
Their square sums are both **182**, their fourth-power sums both **16,562**, and their sixth-power sums differ by **−302,400**. Put the second chart in normalized form (1,6/5,11/5) modulo a sufficiently large prime and read it at frequency 5. The multisets being compared are then exactly these two index triples. There is no common rescaling and independent sign/permutation carrying one generator triple to the other for primes >132: since the first contains 1, any such scaling taking A to B becomes ± one of 5,6,11, and its image of 9 lies outside every signed member of B without modular wraparound. At each linked read r=1,2,3, Taylor's theorem gives difference
```
 840(2πr)^6 n^−6 + O(n^−8).
```
Thus the lower margin exponent six is attained. Among strictly increasing positive triples having maximum coordinate at most 11, the pair is the only square-and-fourth tie, verified below.

The value 182 is also the [first ambiguous non-CM Prym slope degree](https://github.com/eliottcassidy2000/math/blob/7fd2c4a13fe8095ee4da4310202035074d906496/research/euler-riesel-triangular-degree-first-collision.md); that is a numerical echo, not an equivalence of the two objects. The exact structural echo is that preserving several marked projections separates the degree or moment sum that had collided. And 302,400=210·1,440 connects this census numerically to the two-lane quartic gap, without changing the required spectral reads. The [delayed torus-walk bank](https://github.com/eliottcassidy2000/math/blob/8fc66bfe31790545b4d1213cb11cb8937e44b1fa/research/riesel-grid-shear-exact-first-moment-bank-all-divisor-phases.md) concerns return moments instead of linked frequencies; the controls there cannot be substituted for these reads. All statements are finite spectral identities, not an arithmetic Riesel or prime-run bound.

```js
const m=new Map(),out=[];
for(let c=3;c<=11;c++)for(let a=1;a<c-1;a++)for(let b=a+1;b<c;b++){
 const key=[a*a+b*b+c*c,a**4+b**4+c**4].join();
 if(m.has(key))out.push([m.get(key),[a,b,c],key]);else m.set(key,[a,b,c]);
}
if(JSON.stringify(out)!=='[[[1,9,10],[5,6,11],"182,16562"]]')throw Error("tie census");
if([1,9,10].reduce((s,a)=>s+a**6,0)-[5,6,11].reduce((s,a)=>s+a**6,0)!==-302400)throw Error("sixth gap");
```
