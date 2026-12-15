# Removing the Roth form pole on the entire unit torus has an exact polynomial cost

For the binomial f=xᵈ−b yᵈ over Fp, p>d≥1, b≠0, take all marked (x,y)∈(Fp×)² with f≠0. Assume this set is nonempty. The fixed-output, axis-preserving unit-speed tangent from [Weil's sharp form-divisor calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/740d41afdc92146c33d0179236e8bd2d21c63e6d/notes/roth-fixed-output-tangent-exact-form-divisor-pole.md) needs a rational pole symbolically. If the goal is just to agree with it simultaneously at these *actual finite-field addresses*, a polynomial lift with neither axis inverted does exist. Its sharp cap price is usually much larger than that of the compensated output-moving operation.

Write P=p−1, g=gcd(d,P), M=P/g, and let a=1 if t^d=b has a unit solution, a=0 otherwise. Then the least degree of a univariate polynomial representing (tᵈ−b)⁻¹ on all nonroot units is

  L = P − (1+a)g.

The least total degree N of a bivariate polynomial representing 1/f at all marked addresses is exactly

  N = P−d      if d ≤ (1+a)g,
  N = 2P−d     otherwise.

Consequently the minimum polynomial multiplier-degree toll for the fixed-output unit slope speed is d+N = P or 2P, before head normalization (divide by p^{n−1} at depth n). This calls a tangent unit speed when its derivative on t=x/y at a marked pair is t. It does not demand symbolically unit speed on a characteristic-zero or function-field torus.

## Exact inverse on the slope

Put z=t^g and D=d/g, so z ranges over μ_M and gcd(D,M)=1. If b∉μ_M, then on the whole group
  (z^D−b)⁻¹ = Σ_{j=0}^{M−1} b^{M−1−j} z^{Dj}/(1−b^M).
The indices Dj permute the complete exponent set modulo M, and all coefficients are nonzero. The canonical interpolation polynomial in t thus has degree g(M−1).

If b∈μ_M, choose c∈μ_M with c^D=b and put w=z/c. The set excludes just w=1. On the others, for W=w^D,
  (W−1)⁻¹ = M⁻¹ Σ_{j=0}^{M−1} j W^j.
This follows by multiplying the sum by W−1, which gives M−ΣW^j. Reshuffle exponents in w modulo M, then subtract the top coefficient times 1+w+⋯+w^{M−1}. The coefficient at M−2 is nonzero, because the two reshuffled j values differ and are below p. Thus the canonical degree in t is g(M−2), which is also below the number P−g of retained t addresses. In both cases interpolation uniqueness proves the lower bound on degree, with no assumption that an optimal polynomial is a polynomial in t^g.

## Homogenization and actual tangent

The requirement h(ty,y)=y^{−d}(tᵈ−b)⁻¹ has one radial character. Project any candidate h to it by averaging over simultaneous scale by Fp×; this retains only monomials of total degree congruent to −d modulo P, without increasing total degree. Thus at y=1 the slope polynomial has degree no larger than the greatest such homogeneous degree used; it must be at least L. Conversely homogenize the minimal slope polynomial at the least N≥L congruent to −d. This gives h and proves the exact formula.

For a full polynomial axis-preserving fixed-output tangent, write Dx=xA, Dy=yB. The head relation forces A x f_x+B y f_y=0. The two binomial terms x f_x=d xᵈ and y f_y=−db yᵈ are coprime, so (A,B)=h(y f_y,−x f_x)/d. Its logarithmic slope speed is f h. The minimum d+N follows. Extra tail variables in a polynomial candidate cannot reduce this lower bound if the speed is required throughout each head fiber: specialize the tails to zero in the head coefficients. The optimal head h extends through the whole Witt graph by multiplying the numerator derivation in Weil's construction. It preserves the graph difference and axis ideals, but buys ordinary/discounted input weight of at least (d+N)/p^{n−1} in balanced units.

Examples: p=5,d=3,b=2 gives cost 8, while p=7,d=3,b=2 gives cost 6. Independent direct interpolation checked 3,038 triples for primes 3 through 31. [Hadamard's exact slope-jet remainder](https://github.com/eliottcassidy2000/math/blob/528619084008c822f3c49ca50a37e175c7883da3/research/roth_fixed_axis_discounted_slope_jet_interpolation_20261215.md) handles arbitrary marked packets; this computes the remainder degree in closed form for the exact unit-speed packet. A single selected address or non-Cartesian finite subset may allow much cheaper interpolation, and the released terminal permits neither this new bound nor its all-chart use by default.

Archive: [fixed-output form poles](https://github.com/eliottcassidy2000/abstract-structures/commit/7a62b0d3a71755f9ed4ec4080d8268d8490f49c1), [rectangle parity and cross-coset degree](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d), [rational Frobenius power recovery](https://github.com/eliottcassidy2000/each-problem/commit/a7fb770149c4a326edc7b5655ba211dc47508757), and [coset-rank numeral provenance](https://github.com/eliottcassidy2000/numerology/commit/b8e98b4167cd365de103597e45b3fb92aa61e3ba).
