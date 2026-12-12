# Paired eligibility permits polynomial sieve cutoffs in random Gilbreath

The [power-of-log cutoff theorem](https://github.com/eliottcassidy2000/math/commit/af9d4d7c2b2ab39c92adf64c10e2a1c655952d5d) kept every ordinary wheel candidate eligible and controlled the total rejection hazard before reaching an adjacent pair. A different random model removes that geometric bottleneck by retaining eligibility only in pairs.

Fix 0<alpha<1/beta_2, where beta_2=4.26645... is the dimension-two DHR sifting limit. On a dyadic block [2^j,2^(j+1)), sieve by odd primes strictly below z_j=(2^j)^alpha. Keep as candidates both members of each adjacent pair (x,x+1) contained in the block for which (2x+1)(2x+3) avoids all those primes. Independently retain each candidate with probability 1/2, and start the normalized gap word at a fixed retained site. Its left absolute-difference edge is eventually binary almost surely. For every sufficiently late block, the candidate pairs are disjoint: the prime 3 is present and forbids three consecutive normalized candidates. Deleting the initial finite number of blocks if necessary ensures disjointness throughout.

## Exposure lemma: pair geometry replaces a sparse-distance estimate

Read either direction from any occupied starting site. Before the first complete candidate pair, there is at most one eligible site (the unused mate of the current site, if ahead). Conditional on any history exposed behind the start in this direction, the first and second sites of that complete pair each have next-landing mass at least 1/8. Indeed at most two unretained sites must be traversed, then the required site is retained independently with probability 1/2. Every two-separated set of gap lengths omits at least one of these adjacent atoms. So the conditional price of a tower constraint is at most 7/8, regardless of geometric separation between pairs. For reverse exploration from an endpoint use a specified site conditioned retained, just as in the earlier argument. When capping histories at an endpoint bound, the landing estimate is made in the uncapped law.

## Gap and horizon caps

Fix u with alpha beta_2<u<1. The same dimension-two lower-bound sieve as in the previous note shows uniformly that an interval of length at least X^u inside [1,X] has at least c X^u/(log X)^2 eligible pairs, for large X. To account for a dyadic seam, use a subinterval of comparable length within one block and impose the stricter cutoff X^alpha throughout it. If more than one seam lies within the original interval, a dyadic block or the part after the last seam supplies such a subinterval. For a direct bound, let x be its starting point and H its length. If x>=H then at most one seam occurs in its interior, except for a possible endpoint; if x<H then the largest power of two <=x+H places a full or partial dyadic block of length at least H/4 inside the interval. Shorten the chosen subinterval by one for the two endpoints of each pair. The interval length has a strict exponent margin over z^{beta_2+epsilon} with z=X^alpha. The sieve remainder is smaller than the main term as in the earlier note.

Set X=N(log N)^3 and D=ceil(X^u), increasing a constant if necessary. Partition the coordinate range into D-sized intervals. The preceding count gives total expected retentions >>X/(log X)^2, hence at least N successes outside a summable probability. Every interval of length D has empty-retention probability exp(-Omega(D/(log X)^2)), also summable after a union bound over starting sites. Thus with summably small exceptions the first N gaps are bounded by D and their endpoint by X.

Invoke the deterministic [Chase–Hunter–Tao tower/shadow bounds](https://arxiv.org/html/2607.08712v1) as in the previous note. A bad apex has one of exp(O(D log N)) towers and entails at least N/2 exposed two-separated constraints in one direction. Union over at most X endpoints in the backward direction. The new exposure bound gives
\[
 X \exp(O(D\log N)) (7/8)^{N/2-O(1)}
 = \exp(-\Omega(N)),
\]
since u<1. Borel–Cantelli finishes.

This is deliberately a different candidate process: primes that do not have a sieve-eligible neighbor at distance 2 would be omitted, while eligible members of a pair are then retained independently, not jointly. Independent deletions and the paired candidate set are hypotheses, and there is no implication for deterministic primes. The polynomial cutoff trades first-moment prime density for deeper local sieving.
