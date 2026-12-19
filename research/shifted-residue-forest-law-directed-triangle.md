# A shifted residue mark detects cyclic triangles while preserving forest independence

[Hardy's graphic law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d3f446658f5a0864ac7a39eddd90d476ab4de34a/research/hardy-shared-residue-tests-graphic-cycle-law.md) cannot see edge orientation because a zero difference is invariant under sign. The following finite marked modification keeps the complete forest law, and its first orientation-dependent term comes from directed triangles.

Give each vertex an independent uniform label in an additive group G of finite order Q. Fix a nonzero g in G. An arc u->v fails if X_v-X_u=g, optionally together with its independent private zeros of probability w_e. For a set A of arcs the exact joint failure probability is

    indicator(all signed cycle gains in A vanish) Q^(-|V|+k(A)) product_(e in A) w_e.

A traversal assigns +g along an arc and -g against it. Necessity is telescoping. For sufficiency, integrate the gains on a spanning tree of each component; every other edge is then correct by its fundamental cycle. There are Q choices for the value at each component root and no further choices. Thus forests have the same joint law as unshifted edges, and simple graphs still have pairwise independence. Expanding the failure-indicator generating function by inclusion-exclusion gives the whole shifted law. The price comparison is exact: a compatible subset costs its old rank, and an incompatible subset is impossible, not merely one exponent more expensive.

Take G=(F_3)^d and g nonzero, so Q=3^d. On a triangle, the signed total is ±3g for a directed cycle and ±g otherwise. Therefore its three failures jointly occur with probability Q^(-2) for a directed triangle and never for a transitive one (take all w=1). For any tournament of fixed size with M arcs and C directed triangles, the all-success probability begins

    1 - M/Q + (binom(M,2)-C)/Q^2 + O(Q^-3).

The two-edge terms come from all pairs. The only larger edge sets of rank two in a simple graph are triangles. In particular two classes with different C have different leading joint corrections, even though all individual and pair probabilities match. Reversing every arc is still invisible: negate every vertex label. Thus the two converse size-four classes with one cyclic triangle cannot be separated by this statistic, even retaining the full unlabeled failure deck.

## Exact size-four replay

All-success polynomials in x=1/Q are as follows. The column on the right is the number of orientations among all 64 labelings, not the number of isomorphism classes.

    cyclic triples       polynomial                        labelings
    0                    1-6x+15x²-14x³                    24
    1                    1-6x+14x²-13x³                    16
    2                    1-6x+13x²-10x³                    24

In particular two different cyclic-triple counts give the same aggregate success 6/81 at Q=3, but different marked triple probabilities. Total success can conceal a signature which is present in the labeled pattern. This is the finite orientation analogue of retaining named states rather than relying on a canceling aggregate.

To reproduce the table, for each of the 64 orientations enumerate all 81 labelings by F_3 with g=1. Save every subset A of the failure mask of any labeling. For each saved subset add (-1)^|A| to the coefficient of x^(4-k(A)). A subset is saved exactly when its cycle equations are consistent in F_3. These remain the same in (F_3)^d after choosing a direct sum containing g, so this finite check certifies the polynomials at every d>=1. The calculation is a shifted finite residue observer, not a descent, a cryptographic construction, or a solution to an open conjecture.
