# Inradius and the longest drift chord govern convex Hall windows

Extend the [convex Laplacian inradius result](https://github.com/eliottcassidy2000/math/blob/afdef521c02eea1d1e5e0445b4181c867609c256/research/erdos600_hall_convex_address_domains_inradius_20261214.md) to nonzero drift and killing. Use the [positive twist model](https://github.com/eliottcassidy2000/math/blob/8df310e13bec4058c0163e6e61a0bce8a74c656b/research/erdos600_hall_walk_drift_mass_gap_uniform_crossover_20261214.md) on a fixed finite jump support. Require the second-moment matrix E(ss^T) to have least eigenvalue at least a fixed κ>0. Let D be any bounded convex exponent window with at least one lattice site, r its Euclidean inradius, and ℓ the length of its longest chord exactly parallel to the drift v if v≠0. Then the optimal normalized full-output ℓ¹ amplification, with no shore-size cap, is
```
Theta( 1 / [ δ + (1+r)^(-2) + ||v||/(1+ℓ) ] ).
```
The drift term is zero when v=0. Constants depend only on the fixed support and κ, not on D, its location, or δ. For rational laws the usual denominator clearing gives actual Hall partners; multiplying the partner scales the inverse bound reciprocally.

## Upper bound: one width certificate for each mechanism

The inradius certificate in the convex Laplacian note places D in a slab of width ≤(d+1)r. In its normal direction the projected second moment is at least κ. Orient and translate the normal coordinate so its drift and all its values before exit are nonnegative. The expected increment of its square is at least κ. Optional stopping with bounded overshoot gives exit expectation O((1+r)²); no symmetry is required.

For the drift bound let e=v/||v||. The vector ℓe is the point where the positive ray through e hits the boundary of D−D, since differences in this direction are exactly the chords parallel to e. A supporting unit normal u there gives
```
width_u(D) = ℓ (u·e),   u·e > 0.
```
The strict inequality follows for r>0 since D−D contains a ball of radius 2r. As width_u(D)≥2r, for r≥1 the fixed overshoot can be absorbed into a constant times this width. Stopping the first moment in the direction u now gives E τ=O(width_u(D)/(u·v))=O(ℓ/||v||). For r<1 the quadratic bound already gives O(1), and the stated drift rate is bounded since the jumps are bounded. Finally the nonnegative discounted Green operator contributes at most 1/δ when δ>0. Taking the smallest of these bounds gives the desired summed-rate denominator up to constants.

## Lower bound: the ball and the chord must be kept together

Let B_r be a largest inscribed ball and I be a longest chord parallel to v. Convexity gives (B_r+I)/2⊆D. This Minkowski average contains a round-ended cylinder of radius r/2 and axial length ℓ/2, even if the original ball and chord were far apart. For r above a fixed constant, sample a modulated smooth bump of transverse width c r and axial width c ℓ on a cylinder strictly inside that average. Since ℓ≥2r, first derivatives in the drift direction cost O(1/ℓ), and all second derivatives cost O(1/r²). The sample mass is comparable to the cylinder volume (shrink by a bounded lattice cell to count interior points), and the output pointwise bound is O(δ+||v||/ℓ+r^(-2)). Fixed-size thickening changes its support volume by only a bounded factor. With zero drift use the ball alone.

Take the real or imaginary component retaining at least half the mass, scale by r³ and round, then multiply by one integer clearing all occupied slope denominators. Rounding does not change the order of the ratio, since r^(-2) is in the bound. The common denominator does not move the exponent addresses. The two signed parts are integral Hall profiles and can be realized by connected trees. For bounded r and a nonempty address window a delta mass provides the corresponding O(1) scale at δ=0, and order 1/(1+δ) for general δ; a zero profile, or an identical common atom in both profiles at the marked site, gives a valid pair. No external bound on the resulting shore sizes is asserted.

This replaces diameter by two distinct geometric resources: the inradius for quadratic exit and the maximal **parallel chord**, not the width in the drift direction, for linear exit. It does not address arbitrary nonconvex windows or settle Erdős #600.
