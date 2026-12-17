# A full-product cutoff from the two inverse-discrepancy bounds

Combine the [GRH thin-shore theorem](https://github.com/eliottcassidy2000/math/blob/188ae399d082f1ea714e0ff162d9076e9eff38cf/research/hardy-littlewood-deficit-modular-inverse-discrepancy.md) with the [unconditional trilinear wedge](https://github.com/eliottcassidy2000/math/blob/4448aaba07a188756e1fb46193388025a982fad5/research/hardy-littlewood-inverse-discrepancy-trilinear-wedge.md). Under Dirichlet GRH, for every fixed epsilon>0 the entire signed inverse sum with ab<=X^(45/44-epsilon) is negligible, uniformly in hard product and t prefixes as in those notes. There is no aspect condition in this combined statement.

Indeed first discard min(a,b)<=X^(1/2-delta), with delta a fixed sufficiently small multiple of epsilon. In each remaining dyadic box L<<P X^(-1/2+delta). The Bettin–Chandee wedge then has cost scale
```
P^(17/20) L^(1/4) << P^(11/10) X^(-1/8+delta/4).
```
At P<=X^(45/44-epsilon) this is O(X^(1-11epsilon/10+delta/4)). The newer wedge also contributes; its corresponding uniform product endpoint is 47/46, smaller than 45/44. This is not a contradiction to its improvement on the diagonal: at the worst allowed aspect ratio the older estimate is stronger.

Restore the logarithmic determinant weight by the same prefix partial summation. The full surviving quotient region now has uv<<X^(43/44+epsilon), with min(a,b)>X^(1/2-delta). For bounded aspect the absolute cutoff remains stronger, uv<<X^(30/31+epsilon). No conclusion is drawn about cancellation in the remaining quotient region, or about the triangle deficit itself.
