# Even complete pole collisions leave a finite labeled bridge search

The [residue-peeling reconstruction](https://github.com/eliottcassidy2000/math/blob/536925d7df335461ce5f94520245f6384f014085/research/tournament-clock-multiport-polarization-recovers-pin-bridges.md) gives uniqueness when each observed pole misses some internal bridge. If instead a pole runs through the entire free-site chain, the local residue split can be ambiguous. Nevertheless, with at least two marked free sites, **all physical pin vectors compatible with the full polarized phase data can be enumerated from a finite list**. An interior pinned block of length L supplies at most L! positive candidates, even if all its poles are shared with other blocks. The two exterior blocks then require no further combinatorial choices.

## Cross-boundary entry recovers a determinant, without separating shared poles

Let τ>0 be the fixed off-diagonal magnitude of A. An interior pinned block of length L between two free labels has mass coordinates R_1,…,R_L>0. Its only contribution to the cross-boundary Schur entry is
```
 T_(i,i+1)(λ) = τ^(L+1) / det(A_L−λ diag(R)).
```
The numerator follows from the end-to-end cofactor of a tridiagonal matrix; every other block has no such cross term. This recovers its entire determinant polynomial even at a pole also present in another block. A direct free/free adjacency has no pinned bridge and is skipped.

For fixed A_L, let c_j(R) denote the coefficient of λ^j in that determinant, a homogeneous polynomial of degree j. The simultaneous homogeneous equations c_1=…=c_L=0 have no nonzero complex solution. In fact for any nonzero R with support S, the coefficient at degree |S| is exactly
```
 (−1)^|S| · (Π_(i∈S) R_i) · det((A_L)_(S^c,S^c)),
```
which cannot vanish: the complementary principal minor of a positive definite matrix is positive. This argument works over complex R and needs no inequalities on individual candidate coordinates.

Now impose the measured coefficient values. Homogenizing these L equations in projective L-space gives no common points at infinity by the preceding support argument. Thus the affine fiber is zero-dimensional (any positive-dimensional projective component meets the hyperplane at infinity). Bézout bounds its number of distinct complex points by the product of degrees 1·2···L=L!. In particular there is a finite exact polynomial-system solve; retain only positive real solutions satisfying the marked clip constraints.

## Reconstruction algorithm

Enumerate the Cartesian product of all interior block candidates. For each choice compute and subtract their full Schur contributions from the measured T. At the first and last free site the remaining diagonal responses, if any, belong to the exterior blocks separately; all other residual entries must vanish. For each present exterior block, divide its diagonal by τ² and apply the [endpoint Weyl peel](./tournament-clock-endpoint-cost-probe-recovers-pins.md), which determines the outside labels in order. Re-evaluate the exact rational matrix and the physical active-set inequalities. The total number of surviving marked vectors is at most Π L_j! over the interior pinned blocks. If every interior pinned block has length at most one, the full marked profile is unique, independently of pole collisions.

The bound concerns the measured boundary matrix. It is not a claim that every interior determinant candidate survives the diagonal observations, or that fewer than two observed free sites always suffice.

## The factorial count is sharp for a bridge-only probe

Normalize the diagonal of A_L to one, with off-diagonal magnitude ε. Divide the measured determinant by det(A_L) so that its constant term is one. At ε=0 its coefficient map is the signed elementary-symmetric map on the L masses. A target formed from L distinct positive masses has exactly L! positive permutations, and the Jacobian of the coefficient map at each is a nonzero Vandermonde. By the implicit function theorem, for all sufficiently small positive ε each permutation deforms to a distinct positive solution having the same prescribed normalized determinant. Bézout rules out any more. The normalized off-diagonal √(rℓ)/(r+ℓ) can be made arbitrarily small by increasing the common bias, so the weak-coupling family is within the clock model. Thus the unordered spectrum really can carry factorial labeling ambiguity before the diagonal budget probes are imposed, not merely the familiar twofold reflection.

## Three archive cross-checks

- The [two-prime continued-fraction shell law](https://github.com/eliottcassidy2000/math/commit/a0f5fccff36f1dc8c4070c0da309d45478f8285c) retains a marked sequential order rather than a uniform empty-window average. Here an endpoint continued fraction is likewise sequential, but changing a bridge spectrum by permuting the pins is not an invariant of the full continued fraction.
- The [F₁ visible-mode sampler](https://github.com/eliottcassidy2000/math/commit/8e216674ff22ff401ad17da749fa8bfdc056205c) distinguishes a mode's actual appearance in a named residue read from its presence in the operator. In the inverse budget test, the endpoint recurrence gives a different mechanism for visibility: every pinned eigenvector has nonzero first entry, whereas a centered scalar source can be orthogonal to one.
- The [square/Eisenstein lattice graph split](https://github.com/eliottcassidy2000/math/commit/244cea606b15971190e5ba0224abb636a91c2f96) motivates separating local geometric support from the whole labeled graph. Here no graph-coloring assertion is used: a one-dimensional contiguous block has a single end-to-end cofactor, whereas treating all pins as one unmarked set would lose the bridge determinant. The complement principal-minor test makes that support restriction exact.
