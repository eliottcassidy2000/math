# Exact zero dates and between-date crossings spend the same budget

[Lagrange's zero-date interpolation](https://github.com/eliottcassidy2000/math/blob/697eb9cbf0fe0e3a2a743eb5527c4f0acae76373/research/lagrange-gilbreath-crt-exact-zero-date-interpolation.md) and the discrete Descartes rule can be combined. Linearly interpolate the product rows between consecutive append dates. For a nonzero coefficient vector with r sign changes, one has

    number of exact integer zero dates
    + number of edges with two nonzero endpoint scores of opposite sign
    ≤ r.

Zeros are not double-charged: an edge incident to a zero date does not count as a strict interior crossing, and a flat zero edge contributes only its integer dates. Moreover every list of r such locations can be planted with any prescribed coefficient signs, provided distinct interior locations lie in distinct unit intervals and no interior location borders a planted zero date.

## Interpolated minors and the matching test

Let W be the matrix taking discrete rows to the chosen interpolated rows; each row is either a singleton at its integer date or has positive entries (1−θ,θ) at its two neighboring integer dates. Order the interpolation locations. All minors of W are nonnegative. In any nonzero determinant term, two rows can only be assigned in reversed order if they both lie in the *same* open unit interval. A selected minor then factors over such repeated support blocks: two rows on the same interval contribute θ₂−θ₁>0 when they use both columns, and three rows on that interval contribute zero. All other forced assignments are in order and positive. Thus a minor is strictly positive exactly when its rows can be matched to distinct allowed columns, with the usual order, for distinct sampling locations.

Cauchy–Binet and [the strictly signed discrete minors](https://github.com/eliottcassidy2000/math/blob/7d1c7609615c8c5cdf1079282ba62f98b702dd0d/research/gauss-gilbreath-crt-all-time-minor-signs.md) now give the same strict sign for every interpolated sample minor having such a matching. For the claimed mixed budget, match integer zeros to themselves and each strict interior crossing to its left endpoint. The matches are disjoint because strict interior crossings have nonzero endpoints. The auxiliary-channel determinant proof for exact integer zeros thus applies to the entire mixed list without modification.

For the converse, the stated prescription is matchable by the same left-endpoint rule. One representative channel from each sign run gives an alternating cofactor kernel at the selected locations. Add small coefficients of the required signs on all other channels, correcting on the representatives to retain the zeros. Each prescribed interior root is strict: if the corresponding affine edge were flat zero, replacing that interior root by its two endpoint dates would give a matchable list of r+1 zeros. Both endpoint dates are unoccupied under the prescription; no other interior location is in the same edge and a neighboring interior point can use its other endpoint. The same determinant obstruction excludes those extra roots. The mixed budget forbids any further integer zeros or strict interior roots.

In the product model, an interpolated row at time n+θ is exactly the row at n with a fractional append θ x_(n+1). The result localizes formal channel ties to both complete and fractional appends; it does not claim the fractional mark is a genuine shifted prime.
