# One cap per return dipole gives the sharp two-marginal checkerboards

The [zero-signed-charge construction](https://github.com/eliottcassidy2000/math/commit/662d7d8cec5e10011589722e242b5d01fe3e8ec4) repairs the join of two directed triangles and leaves, at each used return, a dipole of the form s(xbav−xbaw). Here b→a is the marked return, x∈A and v,w∈B. The dipole cancels when the first endpoint x is fixed, but need not cancel when the last endpoint is fixed.

**One cap fixes both marginals.** Choose a second outer A vertex u. If the regular 4-path u b a v w and all regular faces are allowed, its boundary has ABAB projection exactly u b a v − u b a w. All other faces have a nonalternating shore word. Subtract s times that boundary to make the signed checkerboard
`s·(e_x−e_u)⊗(e_v−e_w)` at the same return. If the B edge runs the other way, swap v and w and use the opposite coefficient. To verify the requisite face condition, it suffices that v→w, b→v,w, u→a,b and a→v,w. This is local: a transitive B triangle and a single extra A endpoint. It changes neither the chain's homology class nor any other return fiber, and never introduces BABA.

## Explicit uniform recipe

Add the nine concatenated edge paths of the indicated oriented triangles. For each listed forbidden word, use the signed boundary of the listed 4-paths in order, always canceling the current forbidden word. Then subtract the boundary of each listed cap. In the last two columns the counts refer to the resulting chain.

| Deleted pair | A / B triangles | Forbidden words: repair words | Subtract caps | Total terms | ABAB |
|---|---|---|---|---:|---:|
| 0,5 | 124 / 679 | 2467: 24167, 29167; 4196: 41296, 48296 | 49167, 18296 | 23 | 8 |
| 0,6 | 124 / 578 | 1285: 12385 | none | 12 | 0 |
| 0,7 | 134 / 568 | 3468: 34168, 39168 | 49168 | 16 | 4 |
| 0,8 | 124 / 579 | 4195: 41395, 47395 | 17395 | 16 | 4 |
| 0,9 | 124 / 578 | 1285: 12385 | none | 12 | 0 |
| 0,5 | 134 / 689 | 3468: 34168, 39168; 4196: 41296, 48296 | 49168, 18296 | 23 | 8 |

The extra 0,5 line realizes the alternative minimal return mask. Rotation covers all named cross-shore cards. The construction uses one cap per nonzero return fiber; no new elimination or per-card homology search is needed. Primitivity is unchanged from the common unit-score certificate of the [original repair](https://github.com/eliottcassidy2000/math/commit/662d7d8cec5e10011589722e242b5d01fe3e8ec4). In particular the j=2 template here uses 16 total terms, versus 21 in the [earlier checkerboard table](https://github.com/eliottcassidy2000/each-problem/commit/2ebad36ca900e892704bf4b1469baec017c4f8da); optimality of total support is not asserted. The ABAB supports 8,0,4,4,0 are optimal by that table's named-mask lower bound.

Archive lenses: [restriction kernels depend on the actual bank](https://github.com/eliottcassidy2000/math/commit/dfdb9be32c9f40a69a22b16ca304561a69c0d261), [the H1=0 assumption matters for the older bad-vertex count](https://github.com/eliottcassidy2000/math/commit/5c0950213cc47eb2920c9ce0219c975d557667ea), and [all-bad examples defeated fixed slack](https://github.com/eliottcassidy2000/math/commit/93373ec23f27eeed7aee592b05b03947e73443b8). Here the actual freedom is the explicit cap boundary, not a rank heuristic.
