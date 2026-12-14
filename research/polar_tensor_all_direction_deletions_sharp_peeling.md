# The polar tensor's ternary seed lower bound is sharp for every deletion pattern

Take any number of Brouwer–Haemers factors, and keep any subset of the ten directions in each factor. For the categorical tensor, **the exact minimum number of initial known sites for local triangle peeling equals the mod-3 nullity of the triangle matrix**, under every deletion pattern, including disconnected and edgeless cases. Use the [all-pattern integral Smith table](https://github.com/eliottcassidy2000/math/blob/ab0beae0cfe5cf7af44d4ad93055df856a02cbe1/research/polar_tensor_all_direction_deletions_integral_smith.md) to read this number.

Explicitly, if any factor has no retained directions the graph is edgeless. Otherwise the number of connected components is 3^(Σ_i(4−d_i)), with d_i the rank of the retained directions. If every factor is full the sharp count is 5k+1. In every other case the per-component sharp count is the sum of the following local weights:
- Untouched factor: 5. Other factors retaining 5–9 directions: their own ternary nullity (6,7,8,9,10,11,12 according to the deletion table).
- Coordinate Hamming component H_d on F3^d: 2^d.
- Coplanar retained quartet component D on F3³ with three basis directions and their diagonal: 6.

Multiply by the number of components. This is a sharp reconstruction theorem on these finite hosts; it does not establish the unrestricted #600 asymptotic gap.

## The missing welding rule: delayed activation

For an injective graph-and-triangle map E:A→B, take the graph of E as the diagonal interface in A×B. In the [previous bridge proof](https://github.com/eliottcassidy2000/math/blob/925efef1c4778f633b922d6ac0db941d54d259e8/research/polar_tensor_sharp_peeling_deleted_directions_20261214.md), each planted off-diagonal point was adjacent to a label on this diagonal. That is sufficient, but not necessary. Use instead a monotone pair-label closure:
1. Start with the diagonal as **full** labels. Mark a specified bank of other labels, each with one planted point, but do not call those labels full.
2. When two full labels are joined by an edge, fill the third label of their triangle.
3. When a marked label b is adjacent to **any currently full** label d, fill b and the third label b' of their triangle.

Rule 3 is sound in an extra factor product C by alternating walks: with a single known site in the b-fiber and the d-fiber already full, any edge in C lets the walk alternate b and b' using the third C-site in the full d-fiber. Every connected factor used here has an odd triangle and padding by backtracks; walks of either parity synchronize across all factors. Thus both fibers become full. If C has no factors, a marked point already fills its one-site fiber. Rule 2 is ordinary peeling on whole fibers and holds since each C-vertex lies on a triangle. The order matters: in several sparse-anchor pairs a planted point cannot see the diagonal but does see a bridge that became full later. The certificate for this broader closure is still finite.

## Exhaust all anchor patterns, not all tensor orders

Treat each connected component separately, since peeling cannot cross components. If every factor retains at least five directions, use the [previous sharp proof](https://github.com/eliottcassidy2000/math/blob/41f2182c85816fb6f47b4b03c58313a2b7126a43/research/polar_tensor_five_deleted_directions_sharp_peeling_and_smith.md). Otherwise at least one factor component has type H_1, H_2, H_3, H_4, or D.

- If any H_1,H_2,H_3 occurs, start with the smallest such type. It embeds by independent directions in every possible remaining type (if D occurs, use its three independent directions). Its binary subcube is a peeling seed bank of size 2^d. Keep this anchor while appending all other factors.
- If none of those occurs and D does not occur, start with H_4, which embeds in every remaining spanning retained system.
- If D occurs, use it as the anchor for all other D factors and for polar factors whose retained set contains a coplanar quartet. Among polar factors retaining at least five directions, only the type with five deletions **without** a deleted quartet, mask 87 in the earlier projective convention, lacks a retained coplanar quartet. (This containment is checked directly by the embedded-diagonal replay.)
- If D and H_4 both occur, start with their mixed seed bank (22 sites); H_4 handles any type-87 factors. If D occurs with type 87 but without H_4, start with their mixed seed bank (17 sites). If neither incompatible kind occurs, start with the six-site D seed bank on its own.

The [standalone deterministic replay](https://github.com/eliottcassidy2000/math/blob/f9ee7c60290aaa271eeb0cbbaa33089432c8eb24/04-computation/polar_all_direction_deletions_sharp_peeling_replay_20261214.js) checks all 53 nested pairs, including the delayed activation closure and preservation of every page by the embedding. It checks both incompatible mixed starts by ordinary point-by-point peeling. For each new factor the marked bank has exactly its stated weight, with no change as more factors accumulate, since the diagonal-interface argument uses only the chosen anchor and synchronized walks in the other factors. Starting from one local seed set or the sharp mixed start and inducting gives the upper bound in every case. The integral Smith theorem gives the matching lower bound over F3, so this completes the deletion classification.
