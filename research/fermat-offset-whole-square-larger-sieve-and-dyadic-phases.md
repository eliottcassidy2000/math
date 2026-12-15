# The full Fermat offset test has a uniform square-root sieve

Let M=2^t with t=2^(j−1), j≥3, and F=M²+1. Write a competing representation as (M−h)²+b²=F, with h>0 and M−h≥b≥0. Thus h<(1−1/√2)M and b²=f(h)=F−(h−M)². The user's [three-neighbor sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797366197556419) follows by retaining which of h−1,h,h+1 owns each prime power. Below the whole quadratic-square table strengthens the candidate bound to **O(√H)** uniformly in the rung and in any offset interval of length H, if tested at all good primes up to C√H. This is an upper bound for surviving local candidates; it cannot produce a second orientation.

## 1. A dense local rejection, with uniformly few bad primes

At an odd prime ℓ not dividing F, let χ be the quadratic character of F_ℓ. The allowed h classes are those with χ(f(h)) in {0,1}. The sum of χ(F−x²) over all x equals −χ(−1): count pairs in y²=x²−F using (x−y)(x+y)=F. There are 1+χ(F) zeros of f. Hence the exact number of surviving classes is
```
ν(ℓ)=[ℓ+1+χ(F)−χ(−1)]/2 ≤ (ℓ+3)/2.
```
At primes dividing F, one cannot use this half-table count. But every such odd prime satisfies ord_ℓ(2)=4t: 2^(2t)=−1 and 2t is a power of two. Thus ℓ≡1 mod 4t, implying ℓ≡1 mod8. The supplementary law for 2 forces the order 4t to divide (ℓ−1)/2, so ℓ≥8t+1. Consequently
```
Σ_(ℓ|F) (log ℓ)/ℓ ≤ log F/(8t+1) = O(1)
```
with an absolute constant. This is how the Fermat doubling clock pays for the exceptional primes without a factorization of F.

Use [Gallagher's larger sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa18/aa1819.pdf#page=1) on the odd good primes ℓ≤Q. For a surviving set of K integers, compare the logarithm of all pair differences, at most binom(K,2) log H, with the sum of log ℓ times the number of pairs coincident mod ℓ. By Cauchy the latter count is at least (K²/ν(ℓ)−K)/2. This gives
```
K [Σ_good (log ℓ)/ν(ℓ) − log H] ≤ Σ_good log ℓ − log H.
```
The bracket is ≥2 log Q−log H−O(1), by Mertens' estimate `Σ_(ℓ≤Q) log ℓ/ℓ=log Q+O(1)`, absolute convergence of the correction from ℓ to ℓ+3, and the displayed uniform bad-prime estimate. Choose Q=C√H to make the bracket at least one. Chebyshev's estimate makes the right side O(Q), proving the stronger uniform fence. The earlier dimension-one sieve removes only 0–2 classes per prime by looking at the two flanking values; the new test reads f at **every possible residue h**, removing roughly half the table. Testing just a fixed prime bank is not enough for the stated bound.

## 2. Exact 2-adic measure and the 1/12 odd-sector weight

If h is even, the full square test in Z₂ is exactly h≡0 mod4. Indeed f(h) is odd and f(h)≡1−h² mod8. More precisely, write k=v₂(h). Then h(2M−h)=b²−1 has valuation 2k; of b−1,b+1, one has valuation 1 and the other 2k−1. This retains which sign bears the long zero prefix.

If h is odd, h=1 fails since f(1)=2M and t is even. For h>1 write h=ε+2^k u with ε∈{±1}, u odd, and k=v₂(h−ε)≥2; the sign is unique. Since h±1<M/2 in this fence, k≤t−2. Now
```
f(h)=2^(k+1) [2^(t−k)h − εu − 2^(k−1)u²].
```
The bracket is odd, hence k must be odd, in fact k≤t−3. The first term of the bracket vanishes mod 8. If k=3 the last term is 4 mod8, giving u≡3ε mod8; if k≥5 it vanishes, giving u≡−ε mod8. The square criterion for a 2-adic odd unit gives the converse. So the exact odd phase windows are
```
k=3:       h≡25 ε mod64;
k≥5 odd:   h≡ε(1−2^k) mod 2^(k+3).
```
The two signs are disjoint, and so are the levels. Summing their densities gives (2/64)/(1−1/4)=1/24 of all offsets, or **1/12 of odd offsets**. At finite t the list ends at t−3; in any interval of length H within the fence the count is H/24+O(log(2H)), uniformly. To see the error, count each progression up to k≈log₂H individually, and put all higher k in the two classes ±1 modulo the next dyadic cutoff, costing O(1); the missing infinite density tail has size O(H/2^t). The even part contributes H/4+O(1), so the combined density is 7/24 in that sense. This is a positive residue density, not the signed analytic ζ(−1).

## 3. Signed Collatz transport and the third neighbor

For an odd multiplication-table order n, the sign-marked row n≡ε mod8 can use j=(n−ε)/6 only if n≡ε mod3 as well, hence n≡ε mod24. Then x=4j+ε satisfies
```
3x+ε=4(3j+ε),   v₂(3x+ε)=2 .
```
The + branch is the ordinary odd Collatz step at exact valuation two; the − branch is its signed mirror. This is a complete inverse-coordinate chart, not an iteration on table orders or a Bott periodicity theorem. The mod-eight label is an actual 2-adic square unit gate above, and simultaneously the quadratic-reciprocity gate in the flanking odd tables (with signs 2 and −2); the modulo-three check cannot be dropped.

At an odd ℓ|h the sign branch near b=ε is the unique Hensel continuation with b≡ε mod ℓ. It is exactly valuation-preserving: for h₁,h₂ in ℓZ_ℓ with the same mark,
```
(b(h₁)−b(h₂))/(h₁−h₂)=(2M−h₁−h₂)/(b(h₁)+b(h₂)),
```
a unit reducing to εM mod ℓ. Consequently any unit-scale separation is preserved and the root sign—not just a Jacobi symbol—selects the lift at every precision. This uses the [Fermat/Bott marked clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md), the [valuation-two inverse predecessor](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/collatz_mod6_20260917_extended_collatz_scc.md), and the [Fermat Farey axis fence](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/fermat_farey_edges_and_berggren_leg_fence_20261209.md). The common operation is to retain the signed chart when passing through a local residue, not a collision of the real Bott theorem with Collatz or Fermat primality.
