# Selective winding fault distance without a parity assumption

The [two-sheet certificate](https://github.com/eliottcassidy2000/math/commit/48387b86ea905a07a4952dcec6ccd5ac8b6337ec) recovers all periods. Recovering only one named integral period needs a different test: a simple winding (2,1) changes its first coordinate but evades the first-coordinate parity test. We can still compute its exact weighted fault distance without enumerating simple cycles or assuming any bound on winding coefficients.

Assign oriented dual edges additive labels in an abelian group A, negating when reversed. The labels integrate on a closed walk to the particular period under test (for an integer period use A=Z). Assign nonnegative weights. For every dual vertex r, take a shortest-path tree rooted at r. Let d(v) be its distance and h(v) the sum of additive labels on its tree path. For each dual edge v→w with label a and weight c, check whether h(v)+a−h(w) is nonzero. The minimum of
`d(v)+c+d(w)`
over such checks and roots is exactly the least cost of a simple dual cycle changing the named period. If no check succeeds the distance is infinite. This also works for several selected periods by testing a vector label for nonzero. After root shortest paths it costs one scan of the edges per root; for 0–1 weights the entire distance test is O(V(V+E)) graph operations for a fixed-dimension label. No 2g factor is required if we keep the full winding vector.

## Proof of exactness

Every successful check gives a closed based walk of the displayed cost. Cancel repeated segments, or decompose the walk into simple cycles: at least one simple constituent changes the period by additivity, and none costs more than the whole walk.

For the opposite inequality, take a minimum-cost simple cycle C changing the period and a root r on C. Around C the residuals h(v)+a−h(w) telescope to its nonzero label, so some directed edge v→w has nonzero residual. The clockwise prefix r…v and the remaining suffix w…r are two paths witnessing d(v)+c+d(w)≤cost(C). The argument works even with tied shortest paths and zero-weight edges. It gives an explicit minimum-cost witness (a cycle), as well as the distance certificate.

In the surface model, a difference between closed scalar edge reports is a dual circulation. A support-forest decomposition shows that a change in the named period requires a simple support cycle with nonzero evaluated label; conversely putting a unit circulation on such a cycle suffices for integral reports. For reports in a general abelian group G, a winding coefficient k is visible iff multiplication by k on G is not the zero map. Thus one may use labels in Z/exp(G) when G has finite exponent, or in Z when its exponent is unbounded. For several integer period components apply this test coordinatewise. This gives the minimum sampled support of a genuine ambiguity, and exact correction of t errors and s erasures iff the distance exceeds 2t+s.

This is a selective-observer extension of the Paley and surface gluing work, not a construction of an arithmetic surface.
