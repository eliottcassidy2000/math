# Sharp Hall cancellation in a logarithmic strip with drift and killing

Combine the [log-slope strip](https://github.com/eliottcassidy2000/math/blob/bc149587c984f2bd1d514835a07fe62aa6989801/research/erdos600_hall_laplacian_log_slope_band_stability_20261214.md) and the [normalized walk crossover](https://github.com/eliottcassidy2000/math/blob/8df310e13bec4058c0163e6e61a0bce8a74c656b/research/erdos600_hall_walk_drift_mass_gap_uniform_crossover_20261214.md). In the same fixed-support positive jump model, let both unknown shore sizes be ≤H and require all their slopes to fit in a common log band of width W. Write
```
L = 1+log H, B = 1+min(W,log H).
```
Let n be the unit direction proportional to (log r_i) for the fixed independent rational rails. Decompose the jump drift v into scalar normal component v_N=n·v and tangent vector v_T=v−v_N n. Uniformly over allowed jump probabilities and δ≥0, the exact worst-case normalized inverse amplification, maximized over band locations, is
```
Theta( 1 / [ δ + |v_N|/B + ||v_T||/L + B^(−2) ] ).
```
The upper bound is uniform even for a prescribed location. With no shore budget, take L→∞ and B=1+W; tangential drift then does not enter the strip bound. For a real jump law it can vanish from the sharp rate even with substantial drift along the strip. For actual rational Hall partners the familiar denominator-clearing multiplier scales the read; the displayed formula uses normalized coefficients.

## Upper bound: exit on either axis

On each valuation coset the live support fits in a box of diameter O(L) and a slab of width O(B) normal to n. The killed Green identity applies to their intersection, uniformly in the strip location. Killing gives the rate δ. Stopped first moments in direction n, and independently in the unit direction of v_T if it is nonzero, give inverse exit budgets O(B/|v_N|) and O(L/||v_T||). These directions need not be lattice axes: stopped displacements are bounded by the projected domain diameter plus one fixed maximum jump.

For the diffusive budget, the projected second moment E[(n·s)^2] is uniformly positive for this fixed finite nonzero jump set: n·s cannot be zero for a nonzero integer s by multiplicative independence of the rails. Orient the normal coordinate so its drift is nonnegative, translate it to be nonnegative while inside, and stop its square. The expected squared-coordinate increment before exit is at least that second moment, giving E τ=O(B²). The smallest of the resulting upper bounds is comparable to the reciprocal of the summed rates. No mixing estimate inside the irrational strip is needed.

## Lower bound: an anisotropic integral bump

For B larger than a fixed sufficiently large constant, sample a smooth product bump in a rotated box of width cB normal to the strip and width cL on each tangent coordinate, with c small depending on the rails and jumps. Take its support centered near the origin, in a band of log-width W; both the support and the fixed neighbor expansion have O(B L^(d−1)) lattice sites, and the bump has mass Ω(B L^(d−1)). These volume estimates follow by enlarging or shrinking the rotated box by a fixed lattice unit in every direction. If B is bounded use one marked slope instead; the proposed factor is then comparable to 1/(1+δ), with fixed constants.

Modulate by the character changing each jump sign. The normalized output on the anisotropic bump has pointwise size at most a constant times
```
δ + |v_N|/B + ||v_T||/L + B^(−2),
```
by first-order Taylor expansion and the maximum second derivative O(B^(−2)). At least one real or imaginary part of the modulated input retains a fixed fraction of the input mass. Rounding after scaling by B³ (or by a larger fixed multiple thereof) costs at most O((1+δ) B L^(d−1)) in output, no more than the displayed scale after multiplying by B³ and the support volume. Clear rational slope denominators on the entire box by multiplying by exp(O(cL)), and bound the largest slope by exp(O(cL)). The source mass before this clearing is just polynomial in L; choosing c sufficiently small ensures each source and target budget is ≤H for large H. The signed halves are valid Hall profiles with connected tree realizations.

This proves sharpness over band locations. It does not force examples in an arbitrary prescribed band that may intersect few admissible slopes, nor address general signed transition symbols or the Erdős #600 extremal gap.
