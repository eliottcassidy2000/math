# Two-cluster moment lifts can use a cheaper nonlinear first-bit chart

[Hadamard's unequal displacement scales](https://github.com/eliottcassidy2000/math/blob/d81ca7f204d87120a31f27cc40bc00b99f347db4/research/roth_marked_moments_least_unequal_displacement_scales.md) exactly prices a coefficientwise **identity** first-bit map. Requiring a bijection, not the identity, allows a further sharp saving for his two-pair family. The surviving cross terms are a triangular shear, not independent new moment directions.

## Exact componentwise minimum for the unsigned two-pair chart

For p≥5 let the marks be (0,p^b,1,1+p^c), b≥c≥1, with identical weights (or identical unit weights within each pair). Use the same normalization by the signed moment Jacobian and by the competing input scales. Among integral invertible charts, the exact componentwise least exponents are

    (b+1,b+1,A,A),
    A=max(c+1, ceil((2b+1−c)/2), ceil((2b+1)/3)).

Compared with the identity chart, drop the +1 on the right-hand side of each surviving cross-integrality constraint. The saving can be real: (b,c)=(9,1) needs (10,10,9,9), whereas the identity chart needs (10,10,10,10).

**Necessary pair scales.** If same-pair scales do not both exceed the valuation of the pair separation, the two input balls intersect. Pick two distinct values in the intersection, and swap them; identical weights then give identical moments with different marked inputs. Thus pair scales must be at least b+1 and c+1 respectively. Every coefficient of a proposed chart must be integral: test each univariate restriction at 0,1,2,3,4, where the interpolation Vandermonde is a unit in characteristic p≥5. For a deep output and shallow input the Lagrange denominator has valuation b, and the linear and quadratic numerator coefficients have valuations c and zero, respectively, as in the original proof. Applying the integral constraints at Taylor input powers two and three and using the minimum deep scale b+1 gives the two bounds on A.

**Sufficiency.** At the proposed scales every within-pair nonlinear coefficient is divisible by p. Every deep-input to shallow-output nonlinear coefficient is also divisible by p, since A≤b+1 and c≤b. In the opposite direction integrality follows by the two stated bounds (the fourth-power constraint is weaker). The first-bit value map is therefore `(u_deep,u_shallow) ↦ (u_deep+G(u_shallow),u_shallow)`. It is invertible and its derivative is triangular with diagonal 1 at every point. Hensel lifts all higher bits; no change of marked spaces or scales is hidden in the inversion.

## General identity-budget algorithm: solve a contraction and round

The original coefficientwise bounds are of the form a_j≥L_j and ell·a_j≥a_i+c_(ijell), with integer c and ell≥2. On real vectors define T(a)_j to be the maximum of the lower bound and the finitely many (a_i+c)/ell. This is a monotone contraction of sup-norm factor at most 1/2. Its unique real fixed point a* is the least real feasible vector: iterate T from any feasible vector and it decreases to a*. Moreover the least integral vector is **exactly** ceil(a*) componentwise. Indeed ell·ceil(a*_j) is an integer ≥a*_i+c, so it is ≥ceil(a*_i)+c. Conversely any integer feasible vector dominates a* and hence its ceiling. There is no extra integer compatibility gap. To express a*_j exactly, choose a maximizing branch at each node and follow that directed path until hitting a lower-bound terminal or a cycle; a cycle sums a geometric progression with rate at most 1/2. This describes the optimizer without increasing one digit at a time.

The [dyadic first-bit parity-gate comparison](https://github.com/eliottcassidy2000/math/commit/d478db7d99e76e9895798458c03587809c1f2798) and [marked Newton repair atlas](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023) keep the same distinction: equality of derivative ranks is not equality of first-bit functions. Here the extra freedom is a triangular chart on a fixed four-point carrier, not more marks in the released Roth rows.
