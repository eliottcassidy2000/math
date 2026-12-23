# All extreme rays and sharp size-height bound for binary r-positive word trees

For a tree on N words, assign one distinct binary coordinate to each edge, so every joint marginal cell is a component after removing the corresponding edges. Let C_r be the cone of signed real weights with all order <=r marginal cells nonnegative. Fix r>=3. This completes the [primitive-ray construction](https://github.com/eliottcassidy2000/math/commit/ce708dcfd10b0e6bf9fcd216e135ab69c9a49b1d): not just examples, but all extreme rays and exact maximum primitive mass for a given N.

## Theorem

All extreme rays are either point masses or have the following form on an active subtree. There is a median root. Normalize total M=1. Root has at least r+1 active child branches, each of outward total 1/r. Every other active vertex with incoming total x>0 is exactly one of:

1. terminal: all child totals zero (weight +x);
2. relay: exactly one child total x, others zero (weight zero);
3. splitter: at least r active children, each of total x/(r-1), others zero (negative weight).

Inactive edges and vertices have zero mass. Conversely every rooted construction of this type is an extreme ray.

Let b be the maximum number of nonroot splitters along a root-to-terminal path. The primitive integer generator has mass EXACTLY r(r-1)^b. Over all N-word trees the maximum primitive generator total is

    1,                                  N<=r+1;
    r (r-1)^(floor((N-2)/r)-1),         N>=r+2.

In particular the exact rate is exponential in N, with base (r-1)^(1/r), not just an unspecified Hadamard determinant bound. This concerns primitive EXTREME rays; integer Hilbert basis elements in the interior of higher-dimensional faces are a separate question.

## Proof

Use the local certificate for outward subtree totals x_e from the preceding result: 0<=x_e<=M, top-(r-1) child sum <= incoming total at each nonroot vertex, top-r child sum <=M at every vertex. Every nonzero feasible ray has M>0, because M=0 forces all subtree totals zero. Hence take the section M=1. A median root exists by subtree Helly applied to edge-sides of total >1/2, which cannot be disjoint by two-cut positivity. For this root all x_e<=1/2.

Define P_k(m)={z in R^m_{>=0}: the sum of its k largest entries (or all when m<k) is <=1}. For k>=2 its vertices are precisely:

    0; standard unit vectors; (1/k) times indicator of S, |S|>=k+1.

To prove this, sort coordinates and write z=sum_j d_j 1_[j], where d_j=z_j-z_(j+1)>=0. The inequality is sum_j min(k,j)d_j<=1, so in that ordered sector every point is a convex combination of 0 and 1_[j]/min(k,j). Terms j<=k are averages of unit vectors. Terms j>k are extreme in the full polytope: zero outside the chosen support, every sum of k supported entries equals1, and comparison of overlapping k-sets forces all entries equal to1/k. Units and zero are directly extreme.

At our normalized point all nonroot top-r constraints are STRICT, as top-r <= r/(r-1) times its top-(r-1) sum <=r/[2(r-1)]<1. Individual x_e<=1 is also strict. Thus in a small neighborhood the only active restrictions are exactly the recursive local polytopes: root children in P_r, and each positive incoming vertex child vector divided by x in P_(r-1). Zeros force their descendant totals zero by these same local inequalities.

If any local ratio is nonextreme, express it as the midpoint of two nearby distinct feasible local vectors. Perturb that ratio and scale the totals of each descendant child branch uniformly by its corresponding relative change; zero child branches stay zero by nonnegativity. All recursive inequalities remain satisfied by homogeneity, and the nonroot top-r bounds and upper individual bounds remain satisfied for sufficiently small perturbation by strict slack. Ancestor totals are unchanged. This gives a nontrivial convex decomposition of the original point, contrary to extremality. The same argument applies to the root ratio. Thus all local choices must be vertices of the stated P_k.

At the root a unit vector violates median x<=1/2; the zero choice gives just a point mass. The only other root choice is a uniform supported vector 1/r on >=r+1 children. At all other positive incoming vertices the P_(r-1) vertex list gives exactly the three displayed types.

Conversely the displayed construction is feasible, all child totals <=1/r<=1/2, and the local tests pass. In any convex decomposition of its normalized weights into feasible points, both component root vectors belong to P_r, so extremality of the root vector pins them equal. At every positive incoming vertex, its incoming total is now pinned, so extremality of its ratio pins its children in both terms. Zero branches are necessarily zero. Induct to leaves: decomposition trivial.

Finally every nonroot splitter multiplies the denominator by r-1, every relay preserves it. Therefore all vertex weights are integer multiples of 1/[r(r-1)^b] and a deepest terminal has exactly that weight, proving the stated primitive mass. A path with b nonroot splitters needs at least r+1 root edges and r new child edges at each splitter, all distinct. Hence N>=r+2+rb. This gives the upper bound. Attain it using one continuing child at every splitting vertex, all other children terminal, exactly r+1 root children and r at every nonroot splitter (a comb). Add any extra vertices as zero-mass offshoots, preserving the local vertex choices. For N<=r+1 there are at most r coordinates, so the full joint table is read and the cone is the nonnegative orthant.

## Replay

1,200 seeded random rooted tree/local-choice cases for r=3..6, sizes 7..26, including 160 nontrivial rays. Build all local top constraints (all subsets of prescribed size), verify feasibility and then compute rank of their active coefficient rows in the N variables (M,x). Across 81,875 inequalities checked, all active ranks N-1. The proof covers all trees, rather than inferring completeness from the sample.

## Three archive translations

* [AS-C18 period versus integral cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md): a normalized real ray and its primitive integer denominator are different registers. Here the denominator is precisely the number of genuine splitters, not the number of time steps or relays.
* [AS-C14 modular order-six torsion fork](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/torsion-quotient-forks/archive-notes.md): at a local vertex the relay and splitting operations can have identical marginal total yet contrasting downstream factor; the primitive denominator distinguishes their repeated action. No group-isomorphism claim.
* [AS-C11/12 Pollock fixed-moment vs pointwise coverage](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/archive-notes.md): the local inequalities characterize a cone exactly, but choosing only small integer generators would lose extreme global certificates. This is an explicit finite analogue of separating local feasibility from integral coverage, not a proof of Pollock's conjecture.

The thin comb attains the exact rate and the classification rules out every faster primitive extreme ray. It is separate from the hardness of maximizing unary negative mass on repeated-color multialphabet paths and does not establish a complexity separation or the missing #151 representation theorem.