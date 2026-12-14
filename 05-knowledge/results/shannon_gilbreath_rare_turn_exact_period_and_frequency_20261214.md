# The last turn is the most frequent mixed constant-row word

This combines [Cauchy's winner-cone volume](https://github.com/eliottcassidy2000/math/commit/f514d359a5ca07ecaf5ba5966d06517c13d83b14) with [Euler's minima coordinates and their descent-set weights](shannon_gilbreath_sharp_one_spare_three_decks_20261214.md#eulers-inverse-coordinates-have-permutation-descent-weights).

Take n positive gaps (n+1 strictly increasing integer inputs) in [1,P]. Fix a sign word of k strict, constant rows, then a tail of tie rows, or no tail if k=n-1. For r=0,...,k let D_r count the permutations of r+1 letters with exactly the descents prescribed by the R's in the first r rows. Let w_r=binom(n,r+1)D_r and W=sum w_r. The row minima a_0,...,a_k are independent positive integers and the total gap span is sum w_r a_r. Thus for the number N(P) of matching input tuples,
```
sum_(P>=0) N(P) q^P = q^(1+W) / [(1-q)^2 product_(r=0)^k (1-q^w_r)].
```
Here one factor (1-q)^(-1) accounts for translation and one for unused slack after the final input. Consequently N(P) is an exact quasipolynomial of degree k+2 with **minimal period** lcm(w_0,...,w_k) and leading coefficient
```
1 / [(k+2)! product_(r=0)^k w_r].
```
The rational function is proper; partial fractions prove quasipolynomiality for every P>=0. No root of a denominator factor is canceled by the monomial numerator. A primitive w_r-th root is therefore a genuine pole; a quasipolynomial period must be divisible by every w_r. The pole at 1 gives the displayed leading coefficient. All other poles have strictly lower order.

For k>=2, among all words that use both directions, a word that changes direction **only at its final row** maximizes the count at every P. The other maximizer by reflection has the same weights. Its leading coefficient is exactly 1/k of the pure direction case. An earlier switch has strictly smaller leading coefficient.

To prove the extremal statement, a mixed comparison word of length r has at least r realizations on r+1 labels. At its first switch, the preceding run is monotone and the last comparison is the opposite. The first r values are determined in order once the final value is chosen, and in the increasing-first convention any final value except the greatest is allowed. There are r choices. Appending another comparison adds at least one realization: every old linear extension permits the new label as the appropriate extreme, and there is at least one with the new label nonextreme. In the increasing append case, the old final position cannot be a greatest element of the path order because its prefix was mixed. Some old position is not below the old final position, hence is not below the new one (the new position attaches only to the old final position); an order extending the path can put it after the new one. Reversing order gives the decreasing case. This proves D_r>=r whenever the r-prefix is mixed, in particular D_k>=k. A final-only switch has (D_0,...,D_k)=(1,...,1,k), entrywise minimal among mixed words. The same vector of minima and the same translation remains valid when its span weights are decreased, proving the pointwise count comparison. An earlier switch imposes D_r>1 somewhere among r<k, proving the strict leading-coefficient claim.

Example: n=4 gaps and k=2 rows followed by ties. RR has weights (4,6,4), period 12 and leading coefficient 1/2304. RL has weights (4,6,8), period 24 and leading coefficient 1/4608. Same tie rank, now a different exact period as well as different volume. These comparisons concern full integer intervals, not uniform samples of arbitrary pools or consecutive primes.
