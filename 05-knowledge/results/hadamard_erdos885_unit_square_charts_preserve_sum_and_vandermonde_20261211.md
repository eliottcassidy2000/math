# Unit square charts carry the anchored #885 spacing and resonance without extra local cost

Combine the [arbitrary-order anchored sum law](https://github.com/eliottcassidy2000/math/commit/e1449c9790dd193cee2c9d8d36cc3c5185dba587) with the distinction between free nodes and the square-difference axis. In a sufficiently small square chart, the extra local restriction disappears exactly, not only to first order.

## The square coordinate is an onto isometry

Fix an anchor root d₀. For odd p write d₀=p^a u₀ with u₀ a unit, and constrain d=p^a(u₀+p^b z), b≥1. The normalized square displacement is
```
(d²−d₀²)/p^(2a+b) = 2u₀z+p^b z².
```
Its difference at two inputs is (z−w)(2u₀+p^b(z+w)), a unit multiple of z−w. Modulo p^k it is injective on a finite set with the same source and target cardinality, hence bijective, and the unique inverse passes to the limit.

At p=2, write d₀=2^a u₀ with u₀ odd and constrain d=2^a(u₀+4z), i.e. fix the sign rail of the odd part. Then
```
(d²−d₀²)/2^(2a+3) = u₀z+2z².
```
Again the difference multiplier is odd. This chart is exactly the entire translated ball of normalized square values, and d≡d₀ on that sign rail makes the inverse unique. The exponent 2a+3 is sharp for the full rail: the difference quotient at z=1 is odd. The coarse square map on both signs loses a bit, but choosing a rail restores it.

Consequently any normalized node packet can be realized by actual p-adic squares on the fixed rail, preserving the anchored zero, the exact sum of normalized square displacements, and all pairwise valuations. Any further normalized fractional linear change with unit determinant and denominator constant a unit and variable part divisible by p is itself an onto isometry; the same reasoning transfers through such a coordinate. The anchored sum-price formula therefore applies verbatim in these charts, plus the common normalization exponent times binom(n,2) for the physical square Vandermonde.

## Square entries in the whole grid, locally

Take an anchor R₀=4N₀+d₀² that is a nonzero unit square. Independently choose row displacements 4(N_i−N₀) and square-axis displacements d_j²−d₀² inside p Z_p for odd p, or 8 Z₂ for p=2. Then every entry R₀+4(N_i−N₀)+(d_j²−d₀²) is again a square on the same chosen unit branch. For odd p this follows from the unit square chart above with b=1; at 2 it follows from the rail chart with a=0. The row normalization poses no restriction: 4 is a unit at odd p, and 4(N_i−N₀) is an arbitrary multiple of 8 once N_i−N₀ is even.

Thus deep analytic spacing or determinant constructions in these unit charts *do* retain square nodes and square entries p-adically. At a finite list of primes one may approximate the resulting row variables and root variables by integers to arbitrarily high, independently prescribed precisions by CRT. Distinct positive representatives are available by adding multiples of the joint modulus. The grid is then square modulo every chosen prime power. This is not an integer square-grid construction: it pinpoints why passing arbitrarily many finite square tests inside these compatible unit branches cannot substitute for a global height argument. Nonunit root branches require additional data and are not covered by the unit-entry assertion.
