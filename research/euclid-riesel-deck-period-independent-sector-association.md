# An independent-sector model for every seam lift period

The [stride CDF inequality](https://github.com/eliottcassidy2000/math/blob/925ef90dbb8d61d40991efe5cb6aa4dd271904b9/research/euclid-riesel-deck-lift-period-deficit-association.md) extends to positive association of **all increasing functions of the prime-period valuations**, not just pairs of top deficit events. There is an exact sampling model using independent scalar sector heights, even after conditioning on the seam.

Write d=p^a m, p∤m. In the p-primary double regular gluing module, decompose the prime-to-p group ring Z_p[C_m] by the order e|m of a character. This is an integral direct sum because t^m−1 has pairwise coprime cyclotomic factors modulo p; no splitting of the repeated p-power factors is used. The order-e summand has Z_p-rank φ(e) on the prime-to-p side and is stable under both rotations. These sectors are independent under the uniform law. Conditioning on a given seam only affects e=1, separately for each p, since augmentation kills every nontrivial prime-to-p summand. Thus the sector vectors remain independent.

For e>1 the sector contributes period 1 if zero and otherwise period e times its own p-power period. Indeed a nonidentity prime-to-p power not divisible by e has t^k−1 invertible on that entire sector modulo p; a geometric sum of coprime orders separates the two rotations. Encode its height H_(p,e) as −1 for zero, and as b≥0 if nonzero with local p-period p^b. In this notation
```
Pr(H_(p,e) ≤ b) = p^[ 2 φ(e) (J_p(p^b)−J_p(p^(a−1))) ],   b≥0,
Pr(H_(p,e)=−1) = p^[−2 φ(e) J_p(p^(a−1))].
```
Here J_p(p^b)=Σ_(i=0)^(a−1) p^min(i,b), as in [Hardy's census](https://github.com/eliottcassidy2000/math/blob/3e8c20b714697532ac5d2d728b82c84404489b7e/research/hardy-riesel-deck-seam-lift-period-distribution.md). For e=1 take the p-period height b≥0, with the distribution of the corresponding local seam fiber: its cumulative count is zero unless p^b admits the prescribed local seam value, and otherwise is p^[2J_p(p^b)−2min(a,b+1)], divided by p^[2J_p(p^(a−1))−2a]. A zero sector and a nonzero fixed sector may be merged there because both contribute period one.

Take the lcm of all independent sector contributions to recover the full period. Each contribution is coordinatewise nondecreasing in its scalar height (from height −1 to 0 it can turn on the fixed e-part, then it can only add p-power depth). So any two increasing functions of the output valuations have nonnegative covariance. For completeness, association for independent scalars follows by induction using conditional covariance: in one variable it is the expectation of half the product of the two differences evaluated on independent copies; for more variables, condition on one and apply the induction hypothesis to the others, noting that conditional means preserve monotonicity. Decreasing functions also have nonnegative covariance by negating both.

This representation specifies the joint law and more than pairwise dependence. It is a result about the finite integral clock, not any distribution of consecutive primes or a Riesel covering.
