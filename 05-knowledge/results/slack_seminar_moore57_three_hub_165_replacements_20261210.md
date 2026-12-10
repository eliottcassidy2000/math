# A three-hub transfer argument raises the Moore triple-template bound to 165

December 10, 2026. Uses the [399-dimensional spectral defect](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md), [Euler's small-support trace](https://app.slack.com/archives/C0CR5PHT4LR/p1796933965456129), [Shannon's budget-free two-hub exclusion](https://github.com/eliottcassidy2000/math/commit/10ebed2a1211db43e9395ecddb9306d8b39a5e36), and the [165-edit proof on the sparse touched-branch rail](slack_seminar_moore57_spectral_repair_160_replacements_20261210.md). Every native eight-symbol triple template is at least **165 matching replacements** from a hypothetical actual Moore-57 bank in the common marked-edge chart.

## Exact transfer through a comparison-independent family

Write C for the symmetric comparison adjacency on the point reader, H=C²+C−56I. Let P be a vertex cover of the support graph of H, with k hubs and 57−k leaves. Then the leaf block of H vanishes. In block form put C=[A,U*;U,V]. Consequently
    U U* = 56I−V²−V ≤ (225/4)I.
The block diagonal of U*U is (57−k)I because each comparison block is orthogonal. Compressing the displayed upper bound to any two hub coordinates shows that the corresponding off-diagonal block has operator norm at most k−3/4. By the block row bound,
    lambda_min(U*U) ≥ (57−k)−(k−1)(k−3/4).
For k=3 and 4 this gives 49.5 and 43.25, respectively. Each deleted leaf row costs at most kI from the Gram. This bound retains a lower singular value, not just the previous upper two-hub window.

## Reduce the weight ledger at 164

Only the 56-touched rail could cost R≤164. As before let h count the noncheap touched branches, w_i=(M_i−8)_+, L=Σw_i, and note
    h≥56−floor(R/4)≥15,     L≤(4/3)(2R−280−h)≤44.
Each H edge needs w_i+w_j≥14. H is nonzero, has zero diagonal and commutes with C.

First suppose the reference is isolated in H. All active vertices then have degree at least two, since a single nonzero block in a column cannot vanish at the reference read. By the small-support trace at least nine vertices are active. Let a≥b be their two largest weights. Shannon excludes the case where these two vertices already cover H. Thus the third and fourth largest weights sum to at least 14. Every additional active vertex must have weight at least max(0,14−b), since at least two neighbors are required. Hence
    L ≥ a+b+14+5 max(0,14−b).
In particular L≥42, b≥14 (if b≤13 the bound is at least 45), and a≤16. The cost charge implies h≤16, and a≤16 means no cheap vertex can be active: its incident H edge would need another branch with M≥26. Off the two largest weights at most 16 units remain; the remaining H edges have no disjoint pair (cost at least 28) and no triangle (cost at least 21). They form a star. Thus there is a three-vertex cover.

Apply the transfer bound for k=3. Among the 54 leaves, at most 16−3=13 are active. Restrict U to the inactive leaves. Its squared smallest singular value is at least 49.5−3·13>0. For any leaf j, the block column H_(·,j) is supported only at the hubs. Inactive leaf rows of CH vanish by CH=HC, so the restricted U kills the hub part of this column. Injectivity makes every leaf column zero. This leaves only three active vertices, contradicting the trace bound.

Now suppose the reference is active. There is a center with M≥30 and w≥22. Off this center the remaining weight is at most 22. Thus the remaining H edges either form a star (which would give a two-cover), or are exactly a triangle. To check this, pairwise intersecting edges are either a star or a triangle; adding an extra edge to the triangle would give a disjoint pair. Use the four hubs consisting of the center and the three triangle vertices, and call all other vertices pure leaves. A pure leaf can only attach to the center. If even one pure leaf is isolated, commutation at that isolated row excludes every degree-one column, leaving only four active vertices. Thus we may assume all 53 pure leaves are active.

Normalize the reader frames so the comparison blocks from the center to every other branch are identities. Let J be the column of identities from the center to the 53 leaves, U_1 the three triangle-hub columns of the transfer, and T the triangle block of H. Because every pure leaf has only the center as an H neighbor, evaluating CH=HC on pairs of pure leaves makes the H blocks from the center to each such leaf equal to one fixed self-adjoint X. Evaluate the same identity on pure-leaf rows and triangle columns. The left side is J H_(center,triangle)+U_1 T; the right side is in im J, since it is J X C_(center,triangle). Consequently U_1 T has image in im J. The full four-column transfer [J,U_1] is injective by the bound above, so T must vanish, contradicting the triangle. This closes both reference cases. The other support sizes already cost at least 165.
