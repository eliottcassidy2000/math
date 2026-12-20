# Weighted binary Witt packing is exactly an adjacent matching, in every size and common depth

For m F₂ lanes inside m F₄ lanes at common depth d, sort their positive base weights w₁≤⋯≤w_m. At digit j the weights are doubled j times. The full-target strict source cutoff for additive point retractions is

    1 + (2^d−1) C_m,
    C_0=0, C_1=2w₁,
    C_i=min(C_(i−1)+2w_i, C_(i−2)+3w_i).

So the optimal construction always partitions the sorted lanes into adjacent pairs and singletons. A singleton costs 2w and a pair costs three times the heavier weight. This replaces both the [two-lane weighted switch](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9adf0fdf4d628b83d3558ab75883a4de1100f/research/shannon-project11-witt-weighted-binary-switch-all-depths.md) and the [three-lane case census](https://github.com/eliottcassidy2000/math/blob/fa6039405a1e2c89a0857329c65ced4e840a788e/research/project11-witt-weighted-binary-three-lane-all-depths.md) by a uniform proof. Arbitrary mixing never improves the bound. This is for additive maps and common depth; it does not assert nonlinear, clock-equivariant, or integral optimality.

## Named conjugate columns give an actual monomial

At depth one, let X_i=s_i+α t_i, with α²=α+1 and s_i,t_i binary. Any additive retraction is s+B t for a binary matrix B. In the powers X_i and X_i² the two coefficient columns are v_i and bar v_i, conjugate over F₄, with v_i+bar v_i=e_i, the i-th standard basis vector. Consider the reduced kernel indicator, which is the product of 1 plus each binary output. Any m independent columns give a nonzero monomial of that indicator: the coefficient of the associated product of column symbols is their determinant in characteristic two, and cannot receive contributions from terms using a repeated symbol or fewer than m symbols. To see this after reducing X⁴=X, put copies of X and X² at the two binary positions of each coordinate. Two copies in one position can be replaced by one copy at the other, modulo X⁴=X when the carry wraps. Each carry strictly lowers the number of copies and preserves the reduced positive exponent; the process ends with at most one copy of each symbol. The monomial from m distinct named symbols still has exactly m such copies, proving that its determinant coefficient survives.

## One descending construction produces a matching witness

Build an independent column set by processing the lanes from heaviest to lightest, taking each conjugate pair together. Before a new lane, the span of all processed columns is Frobenius-stable. If the pair increases rank by one, its square column can be chosen: otherwise stability would put its conjugate in the previous span as well, giving zero increase. If the increase is two, choose both columns. Thus each lane contributes one of

    0 (zero columns), 2w_i (square column only), 3w_i (both columns).

Any processed suffix of lanes spans their standard basis vectors e_i, because it contains each conjugate pair. Hence each suffix has rank at least its number of lanes. Equivalently, within every suffix the number of double-column lanes is at least the number of zero-column lanes. At the end total rank is m, so the two counts are equal globally. Match each zero-column lane to a distinct double-column lane to its right, using the suffix condition (scan from right to left and consume one unused double at every zero). Lanes with one column are singletons. The determinant witness therefore costs exactly the cost of some pair/singleton partition with the original named weights. It is at least the cheapest such partition, regardless of how the retraction mixes its coordinates.

## Why the best matching can be adjacent

A pair i<j saves 2w_i−w_j compared with two singletons. Among maximum-saving matchings choose one minimizing the total lengths j−i. A singleton between the endpoints of a pair can replace either endpoint: pairing the singleton with the right endpoint does not reduce the saving and strictly shortens the pair. If two pairs interleave or nest, with sorted endpoints i<j<k<l, their combined savings are 2w_i+2w_j−w_k−w_l. Replacing them by (i,j),(k,l) changes that saving by 3(w_k−w_j)≥0 and strictly shortens the total lengths. Hence in the chosen matching every pair is adjacent. This gives the displayed dynamic program, including tied weights. Conversely the cheapest adjacent partition is attainable by the packed two-lane retraction on each pair and by a single trace on each singleton.

## Depth and scope

At higher common depth, the earlier [top kernel-indicator recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9adf0fdf4d628b83d3558ab75883a4de1100f/research/shannon-project11-witt-weighted-binary-switch-all-depths.md) multiplies the degree of the depth-one kernel indicator by 2^d−1 as a lower bound for any additive lift. The adjacent-pair construction and the separate trace constructions lift and attain the same factor, so the degree is exact. For unit weights the formula recovers the usual packing bound with blocks of two. The proof uses the binary conjugate-column structure, not a generic assumption that all field and lane sizes reduce to sorting.
