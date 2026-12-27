# Four-vertex blocks give a 7n/4 mean query bound for finding a Hamilton path

There is a deterministic adaptive finder for every labeled tournament on n vertices whose expected number of queried arcs under independent fair orientations is at most

    7n/4 + O(n/log² n + log n).

Its worst-case bound is n log_2 n+O(n log log n). This improves the leading fair-input constant of 2 in [Littlewood's hybrid finder](https://github.com/eliottcassidy2000/each-problem/commit/01132c78cd962b1d95be493d4e7b2e1cff497db6); it does not assert optimality of 7/4 or concern counting all Hamilton paths.

## Build four fresh vertices in mean four queries

Query two disjoint pairs to get a→b and c→d. Try b→c; if absent, try d→a. Either success concatenates the paths in the indicated order. In case both fail, the four known cross-to-sink edges are a→b, a→d, c→b, c→d. Query a–c and b–d, order those two pairs by the answers, then concatenate {a,c} before {b,d}. All output edges are certified. The total cost distribution is 3,4,6 with probabilities 1/2,1/4,1/4, hence mean four.

## Merge a fresh block in mean at most three queries plus a small tail

For two certified paths A and B with |B|≥2, test both endpoint concatenations in a fixed order, stopping at success. If both fail, try ℓ distinct internal gaps of A. A gap a_i→a_(i+1) fits B precisely when a_i→first(B) and last(B)→a_(i+1). Query the latter condition only when the former succeeds. Each trial uses 3/2 queries in mean and succeeds with probability 1/4. All queried pairs for these trials are distinct from each other and from the two concatenation edges, even if successive gaps share a site of A, because the endpoints of B are distinct. Conditional on the old history and the two path orders, these cross edges are still independent fair bits: B is fresh and its construction read only edges inside B.

The truncated merge has exact mean 3−(3/2)(3/4)^ℓ before fallback, and fallback probability (1/4)(3/4)^ℓ. On fallback insert B's vertices one by one into the current path, using binary opposite brackets with virtual end sentinels. This works without monotonicity: retain a known left vertex that beats the new one and a known right vertex that loses to it, and use each midpoint bit to shrink the bracket. For four new vertices this costs at most 4⌈log_2(n+1)⌉ additional queries. Previously checked edges can be reused for free.

## Assemble the bounds

Take ℓ=ceil(3 ln ln(n+4)/ln(4/3)). Form an initial path on ℓ+1 vertices by the bracket procedure (handle small n by that procedure alone), and process disjoint fresh groups of four. Handle at most three leftover vertices by the same brackets. Each complete group costs at most 7+O(1/log² n) in expectation. The setup costs O((log log n) log log log n), and cleanup costs O(log n). Worst case, each group costs at most 6+2+2ℓ+4⌈log_2(n+1)⌉, yielding the stated worst-case bound. This same algorithm therefore improves the mean without worsening its leading worst-case coefficient.

Direct replay: all 64 four-site tournaments yielded certified paths; the cost counts were 32,16,16 at costs 3,4,6. All 21,840 possible banks of candidate cross-edge bits over ℓ=1–6 reproduced the truncated merge mean and fallback probability exactly.

Archive lenses: [opposite-bracket insertion](https://github.com/eliottcassidy2000/math/blob/97abcf5a9e7be5fac40e511b25fb8a12a1578fd0/05-knowledge/results/tournament_cube_routing_and_triangle_flux_20261209.md#L7-L13) guarantees a fallback on arbitrary orientations; [fiber option trees](https://github.com/eliottcassidy2000/math/blob/97abcf5a9e7be5fac40e511b25fb8a12a1578fd0/05-knowledge/results/harmonic_unsigned_tournament_fiber_factorization_20261210.md#L8-L20) separate the internal option from the block interaction, here by disjoint edge queries rather than a module assumption; [planted forest law](https://github.com/eliottcassidy2000/math/blob/28d8adc9e89b0ba0f600ab6def8fa5e7133375f2/05-knowledge/results/session31_mirror_mrb_20261022/HAMILTONIAN_FOREST_SIZE_BIAS.md#L23-L34) highlights the distinction between path edges already exposed and fair untouched edges.
