# Equality at the sharp linear probe budget forces a spread

Use the [sharp budget by minimum orbit rank](https://github.com/eliottcassidy2000/math/blob/ebf66cd0b3ff55398006606375700ba507c3322e/research/grassmann_rank_probe_sharp_budget_by_minimum_orbit_rank_20261214.md). Over F_p let Q=p^r, Θ_m=1+Q+…+Q^m. Say a family of subspaces W of dimension at least r in V blocks an m-coordinate probe if every linear map V→F_p^m annihilates at least one W. This is the coefficient-map obstruction in the elementary abelian fixed-count rank identity.

**Rigidity.**
1. If a blocking family has exactly Θ_m members then d=dim V≥r(m+1). At equality in ambient dimension all W have dimension r and form an r-spread (each nonzero vector is in exactly one W).
2. For m=1, even in arbitrary ambient dimension, every family with Θ_1 members is an r-spread inside a common 2r-dimensional support.
3. For m=2 in the smallest ambient dimension 3r, every obstruction of size Θ_2 is, up to linear equivalence, the family of F_(p^r)-lines in F_(p^r)^3. Thus the known field-reduction example is the only one at that tight two-coordinate corner. This does not classify larger ambient rank or all m≥3.

## Hyperplane budgets force the smallest ambient rank

For every hyperplane H, the subfamily entirely in H blocks every (m−1)-coordinate map on H: extend the map to V and append a functional with kernel H. By the sharp budget bound it has at least Θ_(m−1) members. A d-dimensional ambient space has (p^d−1)/(p−1) hyperplanes, and an s-dimensional member is contained in (p^(d−s)−1)/(p−1). Averaging gives

    Θ_(m−1) ≤ Θ_m (p^(d−r)−1)/(p^d−1),

which reduces to p^(d−r)≥Q^m by Θ_m=Q Θ_(m−1)+1 and Θ_m−Θ_(m−1)=Q^m. When d=r(m+1), both inequalities in the average are equalities, so all members have dimension r and every hyperplane contains Θ_(m−1) of them.

On projective points record the multiplicity function counting how many W contain each point. Its hyperplane sum is constant, because exactly Θ_(m−1) members meet a hyperplane in dimension r and the others in dimension r−1. The projective point–hyperplane incidence matrix has Gram with positive constant diagonal minus off-diagonal, hence has full column rank over Q. Thus the point multiplicity is constant, and the total count Θ_m(p^r−1)=p^d−1 forces it to be one.

## The one-coordinate critical cover

Dualize: the Q+1 annihilators U_i=W_i^⊥ have codimension at least r and cover V*. Fix U_i of any codimension s≥r. Outside U_i, every other U_j contributes at most p^(d−r)(1−p^(−s)), since its overlap with U_i has at least its own size times p^(−s). The Q such bounds sum exactly to the size of the outside of U_i. Thus every bound is attained: all other codimensions are exactly r, all relevant intersections realize the minimum possible dimension, and outside U_i the sets are disjoint. Do this with each i. In particular every pairwise intersection is contained in every third U, so they are all the same subspace C of dimension d−2r. Quotienting by C gives an r-spread in dimension 2r. Dualizing back puts the W_i in the common support C^⊥ as an r-spread. This equality analysis adds to the sharp finite-dimensional subspace covering count in [Khare, Vector spaces as unions of proper subspaces](https://arxiv.org/abs/0803.2746).

## Two coordinates: every pair spans a partitioned flat

At d=3r the full family is already a spread. Given any two distinct members, take a hyperplane H containing their 2r-dimensional span. The members lying entirely in H number exactly Q+1, and block one coordinate on H. By the previous section they form a spread of a 2r-dimensional support inside H. That support contains the two chosen members, so it is their span. Thus every pair-span is partitioned by spread members. This implies the usual normality condition for spans of any number of members, by induction: any vector in a larger span is the sum of a vector in a previously partitioned span and one in the next member, hence lies in a partitioned pair-span. In ambient dimension 3r a normal spread is Desarguesian by the standard [field-reduction characterization](https://arxiv.org/pdf/1310.8522#page=4). Conversely the trace-coordinate argument in the sharp budget construction shows that the extension-field lines block every two-coordinate probe. The field reduction is forced by finite critical incidence, not supplied as an assumption or claimed to glue across characteristics.
