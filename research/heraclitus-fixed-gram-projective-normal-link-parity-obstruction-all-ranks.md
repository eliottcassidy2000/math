# A projective normal link gives a fixed-read parity obstruction at every real Gram rank

2026-12-22. Independent audit and extension of [Neményi's exact high-rank frontier](https://github.com/eliottcassidy2000/math/blob/095f73472b80b9d6f0f5f5d150cb125de59caad4/research/nemenyi-fixed-positive-gram-inertia-sunflower-exact-high-rank-frontier.md). Its m=4,d=2 local RP² obstruction is correct: the relevant link need only have that cohomology, not be literally the identical embedded manifold. His sunflower improves our [disjoint-block fixed construction](https://github.com/eliottcassidy2000/math/blob/d79a5a633e404c8685869ca75e25968e50cd9ca4/research/heraclitus-fixed-positive-gram-bank-inertia-kernel-block-saving-and-stability.md), and the high-rank lower bound passes: a two-dimensional kernel connects antipodal indefinite directions, which for 2d>m forces a direction with both inertia indices <=d−1, and the common rank-one diagonal repair produces actual admissible Grams.

New theorem: let X_d be the space of m×m PSD real diagonal-one matrices of rank <=d, 2<=d<m, and g=(d−1)m−d(d−1)/2. Whenever m−d is EVEN (and >=2), no fixed bank of g+1 linear measurements is injective on X_d. Thus every fixed positive mixed-intensity bank needs at least
    g+2+2E+F
with E arbitrary corruptions and F flagged erasures. This is strictly one above the [sharp adaptive g+1+2E+F budget](https://github.com/eliottcassidy2000/math/blob/50fc9f4aa944b45e29c5845fc0c1b28312852d59/research/erdos-mixed-positive-gram-tomography-exact-all-rank-adaptive-budget.md). It does not assert equality in all ranks, nor a greater lower bound when m−d is odd.

## Local chart at the rank-(d−1) stratum

Set r=d−1. Choose any rank-r Gram G0 and reorder r independent labels first. In a neighborhood its leading r×r Gram A is positive definite, diagonal-one. Write blocks G=[[A,B],[B^T,C]]. By the Schur complement PSD and rank <=r+1 are precisely
    C=B^T A^(-1)B+zz^T
for z∈R^(m−r), unique up to simultaneous sign (including z=0). The diagonal-one restriction gives b_i^T A^(-1)b_i=1−z_i² for each column b_i. For z sufficiently small this means
    b_i=A^(1/2) sqrt(1−z_i²) u_i,  u_i∈S^(r−1).
At the chosen rank-r point all z_i=0; fixing a small local spherical chart around each u_i gives a genuine continuous semialgebraic chart (positive matrix square root is semialgebraic). For r=1, the u_i are just fixed local signs. The chart inverse recovers A and the normalized u_i from B and the residual diagonal, and recovers z modulo sign from the rank-one positive residual. Thus the actual local germ is
    R^(g_r) × cone(RP^(m−d)),
    g_r=(r−1)m−r(r−1)/2,
and g=g_r+m−d+1. This is stronger than a generic dimension calculation; it retains the lower-rank normal sign quotient.

## Local cohomology forces a fixed obstruction

Write n=m−d (>0). A product with Euclidean g_r coordinates shifts local reduced link cohomology by g_r (the link is the join of S^(g_r−1) and RP^n, i.e. its g_r-fold suspension; for g_r=0 just RP^n). Hence the local relative integral cohomology in degree g is
    H^g(X_d, X_d\{G0}; Z) = ~H^n(RP^n; Z) = Z/2
when n is positive even. This follows directly from the usual projective cellular chain boundary maps 0 and 2, or the top cohomology of a closed connected nonorientable manifold.

Suppose a fixed linear map into R^(g+1) were injective. X_d is compact semialgebraic, so its image is semialgebraic and the map is a homeomorphism onto it. Apply the [local semialgebraic conic structure theorem, Prop. 3.36](https://pbrdng.github.io/rag.pdf#page=61) at the image of G0. Its link L is a compact locally contractible semialgebraic subset of the small ambient sphere S^g, and the local relative cohomology gives ~H^(g−1)(L; Z)=Z/2. It is proper: a sphere itself has zero such torsion. By [Alexander duality, Hatcher Corollary 3.45](https://pi.math.cornell.edu/~Hatcher/AT/ATch3.pdf#page=71), this group equals ~H_0(S^g\L; Z), which is free abelian. Contradiction. Fewer rows also cannot inject because they could be extended by zero rows to g+1. This proof applies to any fixed continuous semialgebraic encoder, not just positive mixed oracles. It does not apply to the adaptive final probe, whose global map can be discontinuous in earlier reports.

For corruptions and erasures in a fixed bank of g+1+2E+F reports, keep g+1 of them; that subbank has a collision. Erase F others and split disagreements in the remaining <=2E reports E apiece. Thus the proposed smaller budget cannot succeed.

## Consequences

- d=2,m even: fixed >=m+1+2E+F, adaptive m+2E+F. At m=4 this matches the exact five-read bank. At m=6 it gives >=7 (anchored upper 9 before errors), without any genericity assumption on the underlying phase configuration.
- d=m−2: g=M−3, so this proof alone forces M−1 fixed rows, matching the inertia-sunflower bound and independently corroborating the high-rank frontier for all m>=4.
- For m=7,d=3, g=11, so fixed >=13 vs 12 adaptive; for m=8,d=4, g=18, so fixed >=20 vs 19 adaptive. These are lower bounds, not a claim that the fixed upper matches.
- The obstruction arises exactly at the rank-(d−1) locus, which a generic rank-d analysis misses. Hadamard's [Clifford-scalar physical theta realization](https://github.com/eliottcassidy2000/math/commit/93b6f2707aef0b91c1b27cbb0e177e490671bc48) realizes the full real Gram family up to its rank capacity; the same fixed/read separation thus applies within that scalar determinant oracle, but not to arbitrary U(D) matrix-valued Wilson probes.

## Three archive routes
- [March cone tower and tournament simplicial cells](https://github.com/eliottcassidy2000/math/commit/7af21609c9133562386c570c7bfb8218788a2c0e) keeps cone strata separate from an H-value enumeration. Here an actual local link records the singular boundary, not an H-spectrum heuristic.
- [March tournament relative homology local-to-global audit](https://github.com/eliottcassidy2000/math/commit/22c87460e9563ca19fe5d6751f88ad1d9bc931af) distinguishes local fillability from global information. Here a local RELATIVE integral cohomology class obstructs an entire measurement embedding.
- [Golay projective centroid three-seam torsion](https://github.com/eliottcassidy2000/math/commit/ec1ca0f3dc7a938c0d79a31570ff7b30c83dd453) distinguishes fixed-coordinate numerical counts from moving projective marks. Here a surviving order-two class, rather than extra continuous dimension, forces the additional fixed read.

No external novelty or broader embedding-optimality claim. Exact-real fixed lower bound, separate from precision costs and unrestricted conjectures.
