# Exactly which minimal circuit tests need a spare copy on a tree

In [Neményi's fundamental-circuit overlap model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/595ae5cdebcfcb09e7159b70e72180d00a8bb132/notes/tournament-relation-code-minimal-circuit-obstruction-tests.md), the test on a direction relation is its quadratic lift-square bit. Assume the fundamental-circuit overlap graph is a tree T. Read every minimal circuit once. **The indispensable reads are exactly the paths (including one vertex) all of whose vertices have ambient degree ≤2.** If the induced forest on those vertices has path components of sizes L_i, then exactly Σ_i L_i(L_i+1)/2 duplicate circuit reads are necessary and sufficient to withstand one flagged erasure. This counts duplication of the whole distinct-circuit bank, not the minimum size of an arbitrary fault-tolerant subbank.

## Connected subsets are the minimal circuits

Fundamental relations have separate nonbasis coordinates, and adjacent vertices share a basis coordinate. No such coordinate occurs in three fundamental relations since that would give a triangle in the overlap graph. If a set of vertices is connected, any nonempty proper subset separates some tree edge inside it, leaving a basis coordinate that cancels in the full sum but survives in the proposed subrelation. If the set is disconnected, the fundamental circuits from distinct components share no coordinate, so its sum is not minimal. Thus the available test points are exactly the nonempty connected subsets S of T. The paths form a basis of quadratic readings by shortest-path triangularity.

## Expressing every subtree square in the path basis

Write q(S)=Σ_(v in S) a_v + Σ_({u,v}⊆S) b_(uv). For u≠v, let P be the path between them and u',v' the neighbors one step inward. Then

    b_(uv) = q(P) + q(P removing u) + q(P removing v) + q(P removing both),

with q(empty)=0. Also a_v=q({v}). Substitute these identities into q(S). For a nontrivial path P⊆S with endpoints u,v, its coefficient is

    (1 + [number of outward neighbors at u in S])
    ·(1 + [number of outward neighbors at v in S]) mod 2.

Indeed P can come from itself, from extending at either end, or from extending at both ends. This coefficient is deg_S(u)deg_S(v) modulo 2. A singleton v instead has coefficient 1+deg_S(v)+binom(deg_S(v),2), from its own value, one-edge extensions, and two-edge paths centered there. Thus a subtree read equals the XOR of path reads joining pairs of odd-degree vertices, together with its singleton reads at vertices of degree 0 or 3 modulo 4.

Any branched subtree read is already in the path span, so it is not indispensable. For a nontrivial path containing a branching vertex of the ambient tree, make a branched subtree with the path coefficient one: append one outside neighbor at an interior branching vertex, or append two outside neighbors at a branching endpoint. The endpoints have odd degrees in both cases. For a branching singleton use its three-leaf star. These produce replacement reads. Conversely if every vertex on a nontrivial path has ambient degree ≤2, its coefficient forces both endpoints to have degree one in the containing subtree, which then has no way to extend the path. A low-degree singleton appears only in its own singleton read. This proves the classification. Equivalently, a nonzero quadratic can be supported on just one available circuit read precisely for these low-degree paths.

For one erasure, each indispensable read needs its own spare copy. If all are duplicated, erasing any one reading leaves full rank, since every other read was already redundant. The low-degree induced components are paths and have L_i(L_i+1)/2 subpaths each. As examples, for a path of k vertices every read needs a copy; for a star with k≥3 leaves only the k leaf singleton reads do. Independent binary row elimination checked the classification on 114 connected-subset tests in paths and three branching shapes.

The [cube relation-code obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c8dbdd07c405298fb9cd541bf751f77618376f9b/notes/heraclitus-cube-square-comparison-descent-relation-code-20261215.md) supplies the quadratic bits, the [CRT read-loss comparison](https://github.com/eliottcassidy2000/math/blob/d29e6e472be40a87aec3c9327f268e5741fde793/research/selfridge_fermat_crt_clock_exact_fault_budgets_20261215.md) separates a flagged erasure from an unknown error, and the [directional averaging graph](https://github.com/eliottcassidy2000/math/blob/742816c30903cdd664c0884f169103814e3cd8f1/research/absolute_shtuka_wild_conjugacy_character_support_20261215.md) suggests pricing the actual overlap graph rather than just the count of generators. This is a marked finite tree test, not an arithmetic descent result.
