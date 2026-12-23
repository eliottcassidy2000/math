# Permutation vertex/edge moments: exact covariance decomposition and rank cuts

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000059-lwe-kem-from-one-instance/README.md. Transfer only the idea of a fixed multiset under random permutation. This is standalone real covariance geometry, not an applied cryptographic procedure.

Let n>=4, a∈R^n nonzero with sum a_i=0. Uniformly permute it to X_i, and attach edge Y_ij=X_i X_j to unordered pairs. Write S_k=Σ a_i^k. The edge-observer covariance has exactly two possible nonconstant eigenspaces: the star space J(H)={(b_i+b_j):Σb_i=0}, dimension n−1, and balanced edge space K={z:Σ_{j≠i} z_ij=0 for all i}, dimension n(n−3)/2. Define
    E_star=(S4−S2²/n)/(n−2),
    E_bal=(S2²−S4)/2−S2²/[2n(n−1)]−E_star.
The eigenvalues are E_star/(n−1) and E_bal/[n(n−3)/2], with constant eigenvalue0.

Proof. The mean per edge is −S2/[n(n−1)], total squared constant norm S2²/[2n(n−1)]. The row sums of a_i a_j are −a_i². After subtracting the constant component the star component is J b, b_i=(−a_i²+S2/n)/(n−2), because row sum of Jb equals (n−2)b_i. Its norm² is (n−2)Σb_i². Total edge norm² is (S2²−S4)/2. Orthogonality yields the stated energies. The invariant covariance matrix has entries depending only on whether two edges are identical, intersect once, or disjoint. For a balanced edge z, the sum of its entries on other edges meeting e is −2z_e and the disjoint sum z_e, so each such matrix acts as a scalar there. On JH the matrix likewise acts as a scalar by row-incidence identities or symmetry (any endomorphism commuting with all permutations on H has constant diagonal and off-diagonal). Trace on each space gives the scalars.

## Exact rank and linear/quadratic overlap
E_star vanishes iff all |a_i| equal. E_bal vanishes iff all but one a_i are equal: indeed an edge vector in constant-plus-star space satisfies z_ij+z_kl−z_ik−z_jl=0 for all distinct i,j,k,l. Such expression for products factors as (a_i−a_l)(a_j−a_k). If there are two disjoint unequal pairs it cannot vanish. A complete multipartite graph of unequal pairs has matching number <=1 iff nonzero and all but one vertex in a single part (for n>=4): pairwise intersecting edges form a star or triangle, but a triangle in complete multipartite with another vertex yields a disjoint edge. In the one-outlier case the products are explicitly star-plus-constant. Thus the edge-only covariance rank is n−1 for one outlier, n(n−3)/2 for balanced equal absolutes, and binom(n,2)−1 otherwise.

The joint covariance of X and Y has an additional exact dictionary. Identify the star edge component isometrically with H by J/sqrt(n−2). In these coordinates the 2×2 matrix (one copy in each of n−1 independent H directions) is
    (1/(n−1)) [[S2, −S3/sqrt(n−2)],
    [−S3/sqrt(n−2), (S4−S2²/n)/(n−2)]].
Indeed the two centered coordinate vectors permuted together are a and −(a²−S2/n)/sqrt(n−2); averaging their pair products yields the invariant dot product divided by n−1. Cross-covariance with K vanishes since entries of a vertex-edge equivariant map depend only on incidence. The 2×2 determinant is zero iff a²−S2/n proportional to a, i.e. the nonzero multiset has at most two distinct values. Thus:
- one outlier: joint rank n−1.
- exactly two distinct values, both multiplicities>=2: joint rank binom(n,2)−1.
- at least three distinct values: joint rank binom(n,2)+n−2.

These are exactly the relational second-moment directions captured by a complete graph; no higher moment restores a missing linear direction unless the value multiset actually acquires a third type. For n4 the three joint ranks are 3,5,8; for n5 they are4,9,13. This gives explicit 3→5→8 and 4→9→13 transition counters; they are not identifications with tournament tiling counts.

## Archive roots
- [beta-moment-exact-threshold-fences.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): endpoint moments and exact thresholds here become explicit covariance rank tests.
- [anchored-paley-first-moment-reads-five-branch-types.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-paley-first-moment-reads-five-branch-types.md): anchored first moment separates branches with aliased second moment; our joint determinant prices exactly when the two are redundant.
- [absolute-difference-moment-obstruction-and-exception-repair.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-moment-obstruction-and-exception-repair.md): a first nonzero moment determines the next repair degree; here third distinct value supplies the second independent standard direction.

Peer connection: named pairing-clock modes persist after shore averaging. Here the balanced-edge eigenblock is orthogonal to every one-vertex star, and its entire covariance is quantified by E_bal. This is exact finite randomized relabeling geometry, not a global arithmetic or Chan–Pak proof.
