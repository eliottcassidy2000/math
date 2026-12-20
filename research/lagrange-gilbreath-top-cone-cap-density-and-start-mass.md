# Exact cap density and start-phase mass for the Gilbreath top cone

[Cauchy's fixed-cap formula](https://github.com/eliottcassidy2000/math/blob/14bd0ddde868cd8fe62817d23cfb98e2abb2d7a9/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md), [Littlewood's top-height Lucas wheel](https://github.com/eliottcassidy2000/math/blob/670a0b949f3349381c434e275497e04e27be96fa/research/littlewood-gilbreath-top-height-lucas-wheel-transfer.md) and the older [scalar wheel](gilbreath_top_cap_scalar_wheel_and_dyadic_extrema_20261213.md) decide whether a maximal cone can survive. We count **how often a cap survives**, then separately **how many start phases survive on average**. These are densities in congruence models, not densities of consecutive-prime blocks.

Let H be the positive integer raw half-gap cap, with 3 | H. Fix the first odd prime p not dividing H. Write the maximal-height tape as k copies of H, one 1, then l copies of H. Thus n=k+l is the apex depth, n≥1. The mod-3 step allows just one 1, the rest of the tape must use H, and the top height H−1 appears exactly on carry-free splits k & l=0. At any q not dividing H, each run has length at most q−2. Therefore the tightest common run constraint is k,l≤p−2, and a carry-free split exists iff n≤D=2·(largest power of two at most p−2)−1 (i.e. twice that power minus one). Indeed the highest bit of n must be on one side, while all the lower bits on the other side sum to less than it.

## Density among caps with known first excluded prime

For q≥p put
```
b_q(n) = 0                    if q > n+2,
         max(1, n-q+2)        otherwise.
```
For 1≤n≤D, exactly b_q(n) of the q−1 **nonzero** residues of H mod q fail. By the scalar wheel, the inverse residue r=1 fails when q≤n+2; the failures with r≥2 have r≥2q−1−n, giving max(0,n−q+1) more. The bounds on k,l are already satisfied. The zero residue of H always passes at q. Hence the exact relative natural density among caps with first excluded prime p is
```
(1 - b_p(n)/(p-1)) × ∏_(p<q≤n+2) (1 - b_q(n)/q).
```
The product is over primes and follows by CRT. For n>D the density is zero. For p=11 at the last possible depth 15, it is (4/10)(9/13)(16/17)=**288/1105**. For p=7 at depth 7 it is 2/3. These are about caps admitting a template, not the chance a start works.

## Separate start-phase average and the best carry-free split

Let V_q(r;k,l) count normalized phases of the site immediately before the small jump, with r=H⁻¹ mod q. For q not dividing H, the left phase u must lie in [k+1,q−1], and the right phase v in [1,q−1−l]. Each such pair contributes to the unique r=v−u mod q. Sum over nonzero r by removing the pairs u=v:
```
Σ_(r≠0) V_q(r;k,l) = (q−1−k)(q−1−l) − max(q−1−n,0).
```
Since inverse residues permute nonzero cap residues, this divided by q−1 is the mean number of start phases at p. At q>p add q−2 for the zero cap residue, then divide by q. At odd primes q<p the number of start phases is simply q−2, since H is forced to be zero there. The factors multiply on any finite odd wheel by CRT. Dividing by the wheel size gives the joint acceptance proportion if the start phase is sampled uniformly as well.

For a given n and allowed carry-free split, the product in the right hand side expands as (q−1)²−(q−1)n+kl. Thus the split maximizing expected start mass on every such wheel is, up to reflection, **the highest bit alone versus all the lower bits**. All allowed splits have the same yes/no cap density but can have different start mass. At p=5, n=3, the split (0,3) has mean 3/4 and (1,2) has mean 5/4 at p, including the caps that fail. Both pass on exactly 3/4 of those caps. The inequality concerns the average over caps, not an optimal split on each individual cap.

Direct residue tally independently verified 6,276 choices of (p,n,q,k) and 196,876 inverse-residue cases with first-excluded and test primes in {5,7,11,13,17,19,23,29,31,37,41}: for each r and u in range, tally v=(u+r) mod q with 1≤v≤q−1−l; compare the number of zero tallies with b_q(n) and the total with the pair formula.
