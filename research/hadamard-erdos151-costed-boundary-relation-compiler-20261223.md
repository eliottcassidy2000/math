# Costed relation compiler for dense-block boundary gluing

23 Dec 2026. Generalizes the [15-face K6 removal](https://github.com/eliottcassidy2000/math/commit/7f50c88deb507a31b009792fe6d00f02043c839c) to a reusable smaller finite state model. This is an exact reduction for the next omission rung, not a claim all 14-face blocks have been removed.

At an inside site i with residual budget r, suppose its B-mark degrees are d=(d_1,...,d_l), b=sum d. Retain actual marks. Its C graph has at most r-b edges, every B degree-one mark has C degree>=1, every extra vertex degree>=2. Fix arbitrary exterior edge colors. Project the feasible spoke assignments of this C graph onto the l B marks and retain the resulting relation R subset {0,1}^l and its actual C cost c=#C triangles. Private C-spoke variables are existentially eliminated. As before different sites may treat exterior edge colors independently, stronger than physical alias agreement.

**Dominance.** If another admissible record (R',c') has R' subset R and c'<=c, discard (R,c) from a universal extension test: solving the more restrictive, no-more-expensive record solves the actual one and preserves every spare degree. This is the correct partial order; forgetting cost entirely loses the ability to invoke the previous omission rung.

For residual r<=6 the local bank is tiny. When b=0 and r<=5, C-only links have at most five edges and universally extend, so replace by the trivial record with zero cost. When r=6 in a six-site omission chart at incidence ten, b=0 is impossible in a minimal nonselector: the internal link has four edges, lies in a disconnected component (no B edge connects its inside and outside neighbors), and that component is universally extensible. Delete only its pages and reinsert, contrary to minimality. The same argument extends whenever the internal nonempty disconnected component has <=5 edges. This preserves the local min-codegree argument.

Exact enumeration of C graphs with at most r-b edges and at most r-b extra vertices, followed by all frozen masks and variable projections, gives the following Pareto bank counts for sorted B-degree profiles:
    r=2: 2 profiles, 2 records
    r=3: 4 profiles, 5 records
    r=4: 8 profiles, 13 records
    r=5: 13 profiles, 41 records
    r=6: 20 profiles, 111 records (nonempty B only)

For r=6 the supported degree-profile prefix set has 21 members, including the initially empty prefix. One can prune any partial B-mark list at a site whose sorted degree list is not a submultiset of any supported complete profile. This is safe at every stage and generalizes b+ceil(o/2)<=r. For example profile (1,1) at r=6 already has the cheap one-edge OR constraints, the opposite two-edge path constraints, the three-edge one-coordinate pins, and three genuinely more restrictive four-edge records. Their binary relation hex masks with cost are:
    7:1, e:1, b:2, d:2, 3:3, 5:3, a:3, c:3, 2:4, 4:4, 9:4.
Bits index the four assignments in binary order. The diagonal/forced singleton tests cannot be collapsed into the cheaper OR constraints unless their costs and inclusion both permit it.

## Saturated omission cover

Assume the preceding one-fewer-omissions block class universally extends. For a B-multiset and a choice of one costed relation at each inside site, define saturated site iff b_i+c_i=r_i. If some omitted interior face avoids all saturated sites, add that one allowed face. Each of its three vertices has a spare page, so this tighter block and the same marked exterior constraints fit the previous rung. Its extension selects the original block as well. This is valid for abstract independent C signs because the previous proof was universal for exactly those enlarged signatures. Discarded pure C-only components extend independently afterward.

Therefore the only charts worth explicit testing are those for which the saturated inside vertices hit every omitted face. This supplies an exact vertex-cover prune, not a heuristic. When a representative record is cheaper than the actual one the prune may newly apply; dominance proves that is legitimate.

## Cross-board completion mask

For each surviving B pattern, enumerate all assignments of B spokes once. Every pair of equal-valued spokes forces a single interior-edge pin, and use the inside-selector projection to retain only compatible assignments. Give these assignments integer addresses. Each local C relation R is now just a mask of this same address set; the global exact test is the intersection of the chosen masks. If a partial mask intersects the intersection of ALL options on ALL remaining rows, the entire subtree can be accepted immediately. This replaces repeated cross-board replay by bitwise overlap and preserves the choice of the inside selector.

The reduction is valid for every block size and residual budget for which the local pure-C and preceding-rung hypotheses hold. It does not on its own prove cap-ten removal of every 14-face K6; an exhaustive check of the residual-six costed charts remains underway.

Archive: [affine omission kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md), [common frame rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-sign-kernel-common-frame-rank.md), [delayed Schur corner reserve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-schur-signed-phase-rectangle.md). The local relation is the actual retained interface, while its cost tracks the omitted-face reserve. This is a mathematical combination of the two techniques, not a statement that a failed fixed signature can be ignored.

Replay method: enumerate sorted integer degree partitions ds with sum<=r and ds positive, for z=0..r-b choose all at most r-b edges on the l existing marks plus z new labels. Require degree-one B marks to have C-degree≥1, new labels degree≥2. For every C edge color mask enumerate all spoke assignments and project to the l existing bits. Dedup relation masks keeping minimum C-edge count, then remove any relation dominated in both inclusion and cost. This finite computation gives the counts above directly; there are no probabilistic weights.
