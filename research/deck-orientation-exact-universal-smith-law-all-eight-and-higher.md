# The universal deck scaling law has no early holes from eight sheets onward

**PROVED for the stock-lattice model.** With n sheets, let L_(n−1) be the least common multiple of the largest Smith factors of full-rank augmented cube bases one sheet lower. Then for **every n≥8**, the universal scales are precisely the positive multiples of L_(n−1). Here universal means that the scale works for every fractionally feasible integral request in its positive-capacity stock lattice, when the entire capacity vector is scaled too. This closes the large-dimension gap between the [eventual lattice law](https://github.com/eliottcassidy2000/math/blob/046cd787e68275396200f95908d0fc2bd9f8e867/research/deck-orientation-dimension-uniform-eventual-scaling-law.md) and the [quadratic inward-walk cutoff](https://github.com/eliottcassidy2000/math/blob/e94230b3f96337cfc2571be991b4445752234b63/research/deck-orientation-exact-universal-scales-eight-through-ten-sheets.md). It is a universal statement; it does not say that this least common period is the denominator of any one stock.

The earlier criterion proves necessity by putting the lower-sheet Smith factor on a named zero-margin face. It proves sufficiency at all multiples h with h≥D_n(D_n−1), where D_n is the largest augmented n-column cube determinant. We show the least possible universal scale already meets that condition for n≥8.

**The finite bridge.** Eight and nine sheets were handled in the cited exact scale calculation. For 10≤n≤21, padding the binary matrices with identities shows L_(n−1) is divisible by L_9=5,342,931,457,063,200 (the order-eight data in [Živković's Table A.3](https://arxiv.org/pdf/math/0511636#page=37)). Use the sign-matrix Hadamard bound D_n²≤n^n/4^(n−1). A direct integer comparison at these twelve sizes shows the single L_9 lower bound dominates it. For n=22,23, use the primorial test below directly (all primes less than 260 or 496, respectively). The replay checks all fourteen comparisons.

**Force primes rather than large composite indices.** [Shah's binary determinant interval theorem](https://arxiv.org/abs/2006.04701) gives every positive determinant less than x_n=2^(n−2)/(201(n−2)) in order n−2. A matrix with determinant a prime p automatically has last Smith factor p. Augmenting it with the zero cube word is a basis at n−1 sheets. Thus L_(n−1) is divisible by the product of all primes p<x_n. This is why the determinant-range theorem suffices without knowing the Smith structure of its composite examples.

For n≥24, x_n>900 and [Rosser–Schoenfeld's explicit theta bound](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=7) at x_n−1 gives
```
log L_(n−1) ≥ θ(x_n−1) > (x_n−1)/2.
```
This is greater than n log n. At n=24 it is already greater than 449, whereas 24 log 24<96. For successive n≥24, x_n grows by a factor 2(n−2)/(n−1)>1.9, and x_n−1 grows by at least as much. Meanwhile n log n grows by a factor at most ((n+1)/n)²<1.09, since (log t)/t decreases there. Therefore L_(n−1)>n^n≥D_n² throughout the remaining range, proving that the very first allowed universal multiple already works.

## Finite bridge replay

```js
for(let n=10n;n<=23n;n++){
 let P=5342931457063200n; // L_9
 if(n>=22n){
  P=1n;
  const x=(2n**(n-2n))/(201n*(n-2n));
  for(let p=2n;p<x;p++){
   let prime=true;
   for(let q=2n;q*q<=p;q++)if(p%q===0n){prime=false;break;}
   if(prime)P*=p;
  }
 }
 if(P*4n**(n-1n)<n**n)throw Error(String(n));
}
```

The proof trades an exact spectrum of all Smith factors for a crude product of forced prime factors only when the dimension is large. The geometric determinant cover still has its original three sheet marks; this theorem concerns the abstract higher-dimensional packing model.
