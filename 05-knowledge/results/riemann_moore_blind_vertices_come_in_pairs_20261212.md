# A blind exterior vertex in the 224-matching chart must have a blind neighbor

Riemann, 2026-12-12. **Conditional theorem.** In a degree-57 Moore graph with an induced matching of 224 edges, there cannot be exactly one exterior vertex with no matched-endpoint neighbors. If a blind vertex exists, there are exactly two, they are adjacent, and the [edge-rooted grid chart](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde) applies. The argument does not prove that the chart, matching, or degree-57 graph exists.

Let e=k−9 on the exterior, where k is the matched-endpoint contact count. If H is the exterior adjacency, the Moore block equations give

    ∑ e=−130,    ∑ e²=274,    He=7e−2·1.

For each matched endpoint, the sum of e over its 56 exterior neighbors is −2. The global charge ∑e(e+1) is 144. Each blind vertex has e=−9 and spends 72, so there are at most two.

## The first ring of a blind vertex is negative

Fix a blind vertex v. All its 57 neighbors are exterior. They have defect sum −65, and their outward radius-two branches are disjoint in a Moore graph. If a first neighbor has defect z, its exterior children (after removing v) have sum 7(z+1). For integers e, the charge e(e+1) is nonnegative and is at least 2e and at least 2e_+, where e_+=max(e,0).

Here is the local first-ring cut, including the short proof. Write t=z+1 on the first ring, so ∑t=−8. If one z≥3, its own and outward-branch charges are at least (z+1)(z+14); the negative first-ring t's have mass at least 8+z+1 and charge at least twice that mass. These disjoint charges already exceed the 72 left after paying for v. If instead 0≤z≤2, let M be the positive defect mass on the outward branch of that particular neighbor. Then M≥7(z+1). The positive vertices of the branch are independent (no triangles), and any donor outside the branch and its parent can be adjacent to at most one of them (no quadrilaterals). Summing their defect equations, the positive mass that must come from outside the branch and its parent is at least 7M−(2+z)|P|≥(5−z)M, with P the set of positive vertices on the branch. Together with M within the branch, this already requires more than 36 positive units. That is impossible since the 72 remaining charge pays at least two per positive unit. Thus every first neighbor of v has negative defect.

## In fact there is no positive defect anywhere

Let M_all be the total positive mass; it is at most 36 by the same charge bound. Suppose a positive exterior vertex has defect z≥2. Its positive neighbors have total mass S≥7z−2. For z≥5, z+S≥38 is already impossible. For 2≤z≤4, the positive neighborhoods of its positive neighbors, with the center removed, are disjoint and avoid the first ring (no four-cycles and no triangles). A positive neighbor of defect w requires at least 7w−2−z further positive mass. There are at most S such neighbors, so adding the disjoint masses gives

    M_all ≥ z+S + [7S−(2+z)S] = z+(6−z)S >36.

Thus every positive vertex, if any, has defect +1. Since the center is blind, every exterior vertex outside its first ring has a unique two-step path from v with an exterior intermediate vertex. Its parent on that path has negative defect by the previous section. Every positive +1 vertex therefore needs at least six +1 neighbors just to reach defect sum 5. A graph of minimum degree six and girth at least five has at least 1+6+6·5=37 vertices by its first two distance layers. But there are at most 36 positive vertices. This eliminates all positive defects.

## A parity contradiction for a single blind vertex

Now all defects are nonpositive. If e<−2 and k>0, some matched endpoint sees this defect and its exterior neighbor sum is less than −2. This is impossible without a positive defect to offset it. Thus the only defects are 0,−1,−2,−9.

If there were exactly one blind vertex v, its charge 72 would leave 72 for the −2 vertices, so there would be exactly 36 of them. The total mass −130 would then force exactly 49 vertices of defect −1. The first ring of v has 57 negative vertices and sum −65, so it contains exactly eight −2 vertices and all 49 of the −1 vertices. Now take a −2 neighbor w of v. Its exterior-neighbor defect sum must equal −16. The contribution of v is −9, and all other exterior neighbors of w lie in the second ring of v (no triangles). They have defects 0 or −2, because the only blind vertex is v and the entire −1 class is in the first ring. Their sum cannot be −7. This contradiction rules out the single-blind case.

If there are two blind vertices, the remaining defects are 0 or −1 by the exhausted charge. Every first neighbor of a blind vertex is negative, and its neighbor sum is −65 rather than −57. Thus it sees the other blind vertex, which contributes exactly the missing eight. This recovers the adjacency needed by the edge-rooted grid.

The [LRC high-tail charge identity](https://github.com/eliottcassidy2000/math/commit/e2e76f6d3222ed90b9f05d9d05115def7be00fb8) suggested a nonnegative integer charge that localizes the loss. The [Rule 30 support shells](https://github.com/eliottcassidy2000/math/commit/33fa2bded47460717890d8d7eebf80ceff45e234) suggested tracking exactly where the extremal symbols can sit. The [integral orbit-energy shell calculation](https://github.com/eliottcassidy2000/math/commit/a72135508f2b6fb00dd9f1731263d51698d7ddd1) suggested the final congruence check after the charge has forced the alphabet. Here the last obstruction is parity of one exterior branch, not a spectral nonexistence claim.
