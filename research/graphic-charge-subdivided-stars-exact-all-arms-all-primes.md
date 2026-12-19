# Exact connected-subset charge for unequal subdivided stars, at every prime

Extend [Euler's equal-arm result](https://github.com/eliottcassidy2000/math/blob/b8afcdc6c92feb8a30492c913f6d0b2d1b9ac6e4/research/graphic-charge-subdivided-star-equal-arms.md) in the [binary rim hub reduction](https://github.com/eliottcassidy2000/math/blob/85d92302b6e6abc8845c196626bcefc0c12c71b8/research/graphic-charge-many-apex-all-widths-connected-subset-invariant.md). For a star with arms of positive edge lengths L₁,…,L_b, require that every nonempty connected induced subset have nonzero charge over F_p^d. The exact degree is
```
d_min = min_(j≥0) [ j + ceil(log_p(2 + Σ_i floor(L_i/p^j))) ].
```
The minimizing j is a genuine quotient dimension choice: the p^j block erases low address digits while preserving whether the center can be canceled. The result works at every prime and for unequal lengths.

## Necessity: a missing center sum forces a quotient inequality

Write A_i for the distinct prefix charges on arm i, including zero and with |A_i|=L_i+1. Distinctness is exactly the interval condition on that arm. Connected sets containing the center select one arbitrary prefix per arm. Such a charge assignment works iff A₁+⋯+A_b misses the negative of the center mark. Suppose it does. Let H be the stabilizer of this proper sumset, |H|=p^j. In V/H the sum of the projected sets is aperiodic and proper. Kneser's bound there gives
```
Σ_i (|projected A_i|−1) ≤ p^(d−j)−2.
```
For more than two summands, apply the two-set bound successively in this quotient: every partial sum is aperiodic, since a period of it would persist after adding the remaining sets. Since |projected A_i|≥ceil((L_i+1)/p^j), this is the required inequality with floors. The general background for sharp multisumset cardinalities in vector spaces is [Eliahou–Kervaire, Sumsets in Vector Spaces over Finite Fields](https://doi.org/10.1006/jnth.1998.2235).

## Sufficiency: a concrete missing digit label

Given j,d satisfying the inequality, take a subgroup H of order p^j and identify V/H with base-p digit vectors of length d−j in the natural numerical order 0,…,p^(d−j)−1. Put B_i=ceil((L_i+1)/p^j). Restrict the projection of A_i to the initial interval of B_i quotient labels, and select exactly L_i+1 distinct preimages including zero. This is possible because there are B_i p^j preimages. In the additive vector model the integer label of a sum is at most the ordinary sum of its input labels: reducing each digit mod p simply subtracts nonnegative multiples of p times its place value. So all projected sums have label at most Σ_i(B_i−1)≤p^(d−j)−2. Pick the negative center mark above the missing final label and take successive differences along the arms. A center-containing set cannot sum to zero and the prefixes give all needed away-from-center checks.

## Consequences

- In binary, two equally long largest arms recover Euler's extra-coordinate rule. For d₀=ceil(log₂(L+1)), each of those two prefix sets has size >2^(d₀−1), so d₀ is impossible and putting the center separately gives d₀+1.
- For unequal binary lengths 12 and 2, the formula gives degree four, not five: j=0 yields 2+12+2=16, and the long arm requires at least four even before joining.
- At p=3, equal three-edge arms need degree two for two arms but degree three for three arms. For two arms j=0 works with 2+3+3=8≤9. For three arms neither j=0 nor j=1 fits in degree two.
- If the star is used as a connected hub graph on s vertices in the binary rim formula, replace its hub term by the displayed d_min; the all-width degree is min(ceil(log₂ v)+s, v−1+d_min).

The [two-coordinate gluing atlas](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivates selecting a quotient before comparing local costs; [guarded Ferrers allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggests keeping each arm's prefix lengths marked; and the [wheel's nonzero return](https://github.com/eliottcassidy2000/math/blob/45edc5cbe90ec12945b29c896b1d3041ad584fa0/research/tournament-wheel-charge-degree-one-interior-vertex.md) gives the right distinction between an omitted center label and two equal prefixes. This is a finite marked charge criterion, not a global arithmetic descent statement.
