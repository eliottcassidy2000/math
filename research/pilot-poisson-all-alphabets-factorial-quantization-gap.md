# Every pilot alphabet of size at least three has the same singleton rule

The [optimal three-symbol pilot](https://github.com/eliottcassidy2000/abstract-structures/blob/4588629cf405b37fed94cc3acd00fc1af48fcdc9/marked-matching-walk/optimal-three-cell-pilot.md) removes the binary switch near 0.774. In fact for every b≥3, the unique optimal b-symbol pilot partition of X∼Poisson(λ), 0<λ≤1, is
```
{0} | {1} | ... | {b−2} | {b−1,b,...}.
```
This optimizes the explained variance and therefore full limiting TV for a partition fixed after the pilot, by the [full pilot likelihood theorem](https://github.com/eliottcassidy2000/math/blob/f98cdc0d448d337053f85d1357921562c909a732/research/pilot-adaptive-port-bin-true-tv-at-critical-scale.md). It is not a claim about online updates of the questions.

## The cheap-tail inequality

The b=3 case is in the source. Here is a uniform proof for b≥4. Let p_j=Pr(X=j) and L_j be the weighted within-cell loss of collapsing the whole tail j,j+1,… to its conditional centroid. A cell containing two adjacent points j,j+1 costs at least
```
D_j = p_j p_(j+1)/(p_j+p_(j+1))
    = p_(j+1)/(1+λ/(j+1)).
```
For j≥2, replacing the centroid of the tail from j+1 by j+1 only increases its loss. With t=λ/(j+2)≤1/4 the factorial ratios then give
```
L_(j+1) ≤ p_(j+1) sum_{l≥1} l² t^l
         = p_(j+1) t(1+t)/(1−t)^3
         ≤ (20/27)p_(j+1) < (3/4)p_(j+1) ≤ D_j .
```
For j=0,1 use instead L_3≤(20/27)p_3, while D_0≥p_1/2≥3p_3 and D_1≥2p_2/3≥2p_3. Now an optimal quantizer can always be taken as an interval partition: conditional on centroids, assign each point to its nearest centroid and then recenter. For b≥4, an interval partition other than the displayed one merges some adjacent pair j,j+1 with j≤b−2. If j≥2 its loss is at least D_j>L_(j+1)≥L_(b−1). If j≤1 it exceeds L_3≥L_(b−1). Hence it is strictly worse.

For uniqueness beyond intervals, any optimal quantizer can have no equal centroids: merge them and use the freed symbol to split a nonconstant cell, reducing loss. Its nearest-centroid partition, with a consistent choice at ties, must therefore be the optimal interval partition. The centroids of that partition have no ties on the integers (the final tail mean is strictly between b−1 and b; this follows from the same geometric bound on tail ratios, since sum l t^l<1 there). Thus tied reassignment cannot create other maximizing partitions.

For empirical pilot occupancies and any fixed b, the same limit applies: empirical frequencies converge to Poisson, and the squared occupancies are uniformly integrable by the binomial moment bounds. Truncate the occupancy axis temporarily to compare all of its finitely many interval partitions, then restore the tail at uniformly small cost. This works even with pilot-dependent thresholds. The Gaussian variance numerator is precisely λ²/2+(1−λ)(λ−L_(b−1)); the remaining term is the price of the finite report alphabet.

## The loss is factorial, not geometric

For fixed λ (in fact uniformly over 0<λ≤1), as b→∞,
```
L_(b−1) = p_b (1+3λ/b+O(b^(-2))),     p_b=e^(−λ) λ^b/b! .
```
To see this put k=b−1, and compute the tail variance around its left endpoint:
```
L_k = sum_{l≥1} l² p_(k+l)
       − (sum_{l≥1} l p_(k+l))² / sum_{l≥0} p_(k+l).
```
The first term divided by p_(k+1) is 1+4λ/(k+2)+O(k⁻²); the subtracted term divided by it is λ/(k+1)+O(k⁻²), by the factorial ratios. This proves the expansion. At fixed λ the number of symbols needed to lose at most ε of the explained-variance numerator is asymptotic to log(1/ε)/log log(1/ε). This counts the saturation alphabet, not the number of pilot reads.

For the noisier or many-draw regime λ>1, the proof still gives a finite tail rule. Once λ/(j+2)≤1/4 and λ/(j+1)≤1/3 one has L_(j+1)<D_j. This holds for every j beyond a fixed J(λ). Since L_(b−1)→0, it also falls below the finitely many D_j for j<J when b is sufficiently large. Thus for every fixed λ>0 the singleton rule is eventually exact in alphabet size (no cutoff claim at small b when λ>1).

Archive contrasts: [the two-coordinate square boundary](https://github.com/eliottcassidy2000/math/commit/eed82aa3b9584fe127c0dbf934ec52fd78073943) has its own precise improvement after the exceptional low-order state; [the Pell-ranked divisor chart](https://github.com/eliottcassidy2000/math/commit/827a7096c2ee9fdeabf7dd073529c6d224a5c8ad) distinguishes a finite coincidence from the correct extending family; [the opt-in ternary Golay completion](https://github.com/eliottcassidy2000/math/commit/31626563a33f491ffa4c383217fd98d5efa28eab) keeps different marks available for different tests. The Poisson law here is from pilot occupancy, not an assertion about prime gaps or tournament Hamilton coverage.
