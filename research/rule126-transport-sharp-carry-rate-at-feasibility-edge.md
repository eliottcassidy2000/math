# A faster Rule 126 transport rate, including the feasibility edge

The [17-state spectral prefix argument](https://github.com/eliottcassidy2000/math/blob/5446efe6236a5a65847c02734ccd02eeb214beb7/research/hadamard-rule126-transport-frontier-exponential-rate.md) and [short deadline certificates](https://github.com/eliottcassidy2000/math/blob/08f647b5e4265c7e92354986a0688013827e3fec/research/gauss-rule126-transport-feasible-edge-modulus.md) combine with the [common positive digit weight](https://github.com/eliottcassidy2000/math/blob/05670feadd4b47c70e60247da473ae05151dfa5b/research/rule126-stationary-frontier-quantitative-interior-modulus.md). Write ρ=(3+√17)/2, θ≈2.182270910 for the positive carry norm root used in that note, q=θ/ρ≈0.612730184, γ=log₂(1/q), and η=log₂ρ. At width 2^k:

* All three cumulative measures (source, target, physical common capacity) converge uniformly at rate O(q^k).
* The exact minimum displacement cap b_k differs from its limit b by O((q^(1/η))^k)=O(0.765443^k).
* The least moved fraction at each panel's **own exact minimum cap** converges at rate O((q^(γ/η))^k)=O(0.827874^k).
* With continuum and finite caps both feasible and differing by at most one mesh cell, the moved-fraction error is O(q^k), uniformly even immediately at the feasibility edge. In particular the improved fixed-cap estimate holds on every compact interior range.

The estimates are not asserted sharp. No rounding-down feasibility at b is assumed.

## Replace the column count, not the spectral gap

Let β=2/ρ≈0.56155 be the normalized 17-state subdominant eigenvalue. For a physical cylinder of depth j at level k, k−j lower bits are freely summed. After one free bit the transient start state no longer occurs; dead coordinates do not contribute. As in the spectral proof, the difference of the normalized starting row from its Perron row is bounded componentwise on the live core by O(β^(k−j)) times the positive Perron row. The fixed word acts on a nonnegative terminal, so the normalized cylinder difference is at most that relative bound times its limiting mass. The common positive vector w satisfies T_b w≤θw for each digit, so the limiting cylinder mass is O(q^j), rather than the older Stern bound. At j=k the digit bound applies directly even to the transient starting row, giving O(q^k) for either finite or limiting cylinder total.

A binary prefix uses at most one cell at each depth, and the stationary capacity uses at most a constant number at each depth after splitting by the certified carry signs (including the clipped final unresolved cells). On each signed cell the physical common mass is the specified smaller source or target measure. The normalized errors thus sum to O(Σ_{j=0}^k β^(k−j) q^j)=O(q^k), since β<q. The same common vector gives the oscillation bound O(s^γ) on intervals of length s for all three limiting measures, as common capacity is dominated by either marginal.

## Turn cumulative error into cap error and then frontier error

The all-zero carry state reads every column word; its positive Perron coordinate gives the complementary lower bound c s^η for the mass of an interval of length s in either marginal. If a finite CDF differs from its continuous limit by ε in sup norm, their generalized inverses are within O(ε^(1/η)) uniformly, using this bound on either side of the continuous quantile and clipping at 0 or 1. Comparing grid coordinates with cell endpoints adds at most 2^(−k). The bottleneck is the sup of the two-quantile separation by monotone uncrossing, so with ε=O(q^k) the cap error is O(q^(k/η)).

The bounded deadline comparison costs O(ε+(2^(−k)+|b_k−b|)^γ) since the number of certificate intervals is uniformly bounded near the positive limit b. It requires feasibility on each side but no slack, so one can take the exactly feasible b_k and b. This yields O(q^(γ k/η)). If instead the matched caps already differ by at most a mesh cell, the same comparison gives O(q^k) directly, without passing through quantile error at all.

Archive lenses: the [common physical witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) distinguishes actual overlap from a smaller binned total; the [marked start grid lock](https://github.com/eliottcassidy2000/math/blob/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f/research/gilbreath-marked-starts-universal-grid-lock.md) requires the two moving coordinates to be compared on the same grid; [first-cap component shares](https://github.com/eliottcassidy2000/math/blob/69c958157d9588d0e01fe2977d3d88466acb689e/research/rule126-first-cap-left-right-stationary-certified-shares.md) distinguish endpoint certification from uniform slack. Only the fixed Rule 126 transport is concerned.
