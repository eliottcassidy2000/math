# Exact transport group and loop test for the zero-defect Gewirtz charts

2026-12-16. Use the [matrix identification of the 81 zero-defect singleton charts](https://github.com/eliottcassidy2000/math/blob/111c70f981b427e287174e1d8962099b91170017/research/moore57-gewirtz-singleton-charts-are-two-by-two-matrices.md) and [Euler's parallel affine-code replay](https://github.com/eliottcassidy2000/math/blob/e42c4bec97e0dc67a3e2938cbe4bfbe9322d6b92/research/moore57-gewirtz-zero-defect-singletons-affine-code.md). Determine every possible transport of the **whole** code by a permutation of eight cosets and an independent bijection of the nine slots in each coset. Application to physical cross-row Gewirtz comparisons requires identifying the actual coset and slot maps; this calculation does not assume those maps preserve the whole code.

In canonical coordinates, the group consists exactly of
```
M -> A M B + C, or M -> A M^T B + C,
A,B in GL_2(F3), C any 2×2 matrix over F3.
```
The pairs (A,B) and (−A,−B) describe the same linear map. Hence the group order is 81·48²=186624. In particular a transport that fixes all eight **coset names** has just the form M -> M+C or M -> −M+C. It cannot independently sign-switch selected slots or selected matrix directions.

## Why there are no additional nonlinear transports

The pair projection is of size 81 within a shore and 27 across shores, so any transport permutes shores or exchanges them. The opposite-shore projection at a pair of sites detects the matched partition into three triples: two slots at one endpoint have exactly the same allowed opposite slots iff they belong to the same triple. Thus the slot permutation at each site takes its four affine parallel classes to the four corresponding classes. This slot permutation is affine: after an affine change of target coordinates make two of these classes the same coordinate axes, and its action is then an independent permutation of the three row labels and three column labels. Every permutation of F3 is affine. Consequently the induced map on the matrix code is affine (read it in the two coordinates on one fixed shore that determine all four scalar entries).

Subtract a translation, and use transpose to remove a shore exchange. Arbitrary projective-direction permutations on the two shores are realized by right and left multiplication respectively, since PGL2(F3) acts as S4 on its four directions. Remove these actions. A remaining linear map preserving every named read kernel separately acts on the two standard columns independently, as (v,w) -> (A v,B w). Preserving the kernel of v+w gives A=B. Preserving all four row-direction kernels gives that A preserves all four projective lines, hence A is scalar. The only nonzero scalars are ±1, already in the displayed group. Conversely each displayed formula genuinely acts by allowed relabelings at the eight sites. The sole redundancies in the linear parameters come from scalar inverses, giving the count.

## The fixed-chart loop obstruction

For a loop whose composed chart transport returns all coset names:
- a nonzero translation has **no fixed chart**;
- the identity fixes all 81;
- a central sign with translation `M -> −M+C` fixes exactly one chart, namely C/2.

Thus two such sign loops based at the same chart with different translation parts are incompatible. Composing the two produces a nonzero translation. No issue of how to bracket a word enters: it is an obstruction from the actual ordered composition. If two specified same-shore site fibers are fixed pointwise, even the label-preserving transport must be the identity; fixing a single site fiber pointwise leaves only the nine translations in its read kernel. These are falsifiable transport constraints once a proposed branch matching has a named coset comparison. They do not supply those comparisons from a rank bound alone.

Archive transfers: [octavic marked Frobenius](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/research/gauss-octavic-optimal-three-quadratic-frobenius-atlas.md) retains a class representative and a central sign on loops; [the two-tiling matrix frame](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) requires preserving the actual common index sets; [the cost-colored Klein stratum](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/research/heraclitus_gilbreath_klein_cost_stratum_has_one_duality_20261216.md) distinguishes an apparent reversal of a coarse chart from real survival of the marked coloring. Here the transpose swaps shores, while the central sign is exactly what remains when every direction is fixed.

## The doubled weights make *every* nonidentity name-fixing loop fail

[Euler independently classifies the affine singleton transports](https://github.com/eliottcassidy2000/math/blob/d94c42a99a6d98097a62dce2bd2478a67dc4edcc/research/moore57-gewirtz-singleton-chart-affine-transport-group.md). To go from a singleton chart to the physical zero-defect row model, retain its three doubled slots at each coset. Every chart-preserving slot transport preserves the full weight solution set: it preserves the triple partitions and the matched correspondence of their labels, so equality of matched triple *masses* survives as well. Conversely a slot transport preserving the full solution set preserves the singleton code, because each of its 81 singleton charts has 3744 doubled completions.

A nonzero name-fixing translation already fixes no singleton. A sign loop has a unique fixed singleton chart. If that singleton pattern is used, the sign loop acts on each of the nine-site cosets as affine inversion centered at its singleton. Its eight other slots form four disjoint 2-cycles. A fixed doubled subset would have to be a union of 2-cycles, but it has size **three**. This is impossible, on each coset separately. Hence a name-fixing loop fixes a full zero-defect weighted chart **if and only if it is the identity transport**. The group of 162 name-fixing transports acts freely on the 303264 weighted patterns, leaving 1872 orbits. In particular an actual comparison loop with nontrivial central sign would already contradict zero defect even if its singleton matrix alone has a fixed point.

This is a stricter marked-loop test than the affine singleton classification. A physical application still has to exhibit a loop with the appropriate coset maps and preserved weights; no assumption of such a loop is made here.
