# Many separate pencil tests approach the joint 1/2 rationality threshold

This extends the [Chapter 15 rationality threshold on a fixed support point](https://github.com/eliottcassidy2000/abstract-structures/blob/0097ce0e13ad5e952e1d5dc09e873f8dc0e7060f/abstract-concepts/bsd-rationality-sparse-variable-prime-field-mass.md) and [the sharp 3/4 two-pencil average](https://github.com/eliottcassidy2000/math/blob/2f6c0970e2af33ade43f1aca999a04075206fc14/research/shannon-bsd-prime-field-rationality-sharp-half-density-and-height-bound.md). It does not derive the needed sector inequalities from the earlier shortening budget.

For a fixed algebraic point P=(x,y) on a rational elliptic curve write K=Q(x,y), D=[K:Q]. Choose s pairwise nonproportional rational linear forms ℓ_i on (x,y), each considered as an affine coordinate pencil. At all but finitely many primes the coefficients are integral, all pair determinants are units, and x,y generate the local residue fields jointly. In any sector over p in which two pencil values are in F_p, Cramer's rule puts both x and y in F_p. So a degree-one sector passes every test and any other sector passes **at most one**.

Write J_p for the degree-one sector mass using normalized local degrees in K, and L_p for the mean passing mass of the s separate pencil tests. Sector by sector this yields
```
        J_p ≤ L_p ≤ 1/s + (1−1/s) J_p.
```
It requires no independence; it uses the same supported point and the same local degree measure for the entire menu. The mean of J_p over all primes weighted by 1/p tends to 1/D by Chebotarev and the fixed-point (equivalently, degree-one prime ideal) count. Thus
```
        lim average L_p ≤ 1/s + (1−1/s)/D.
```
A harmonic pencil-kernel average above (s+1)/(2s), including untested primes with weight zero, forces rationality *if* each measured kernel fraction is dominated by its corresponding passing mass on the fixed point. For three separate pencils the threshold is 2/3, for four it is 5/8, and the thresholds decrease to the joint 1/2 threshold. For unequal fixed nonnegative pencil weights totalling 1, replace 1/s by the largest pencil weight. Equal weights give the best uniform bound.

Sharpness for menus containing x: on y²=x³−x take (2,√6), use x and any s−1 distinct other rational directions. At split primes all pass; at inert primes only x passes. These two sets each have harmonic density one half, so the displayed threshold is exact for this menu. This is a statement about separate versus joint sector tests, not about Frobenius traces, rank, or a narrowing of the global point-realization hypotheses.

The archive connection to named-minor comparisons is literal: the determinant of **two different pencil directions** is the unit needed to upgrade two local scalar receipts to one joint degree-one receipt. More copies of the same pencil cannot do it.
