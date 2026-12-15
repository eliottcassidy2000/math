# Exact erasure hierarchy for projective moment fields

This extends the [rank-three scalar angular moment code](https://github.com/eliottcassidy2000/math/blob/b87376275857887132e3ffbeeca82c73fe9b09de/research/scalar-angular-rank-three-projective-vector-fields-minimum.md) from one nonzero word to an entire space of indistinguishable words, and connects it to the [weighted tangent graph](https://github.com/eliottcassidy2000/math/blob/814107f9b3f2ffc3f8fb3fd47fc689027571cb5f/research/scalar-tangent-ratio-erasure-exact-bottleneck-profile.md). It applies to the actual rank-three reciprocal-degree-one moment code by that identification. In higher dimension it describes projective matrix fields, not a claim that the raw angular tests have the same kernel.

## The exact read of a specified missing point

Over F_q let V have dimension r. A word is the projective field m_A(P)=Av mod P for a marked representative v of each line P, with A modulo scalar matrices. Let S be the observed points, W their span, d=dim W. Choose a basis of W from S. Make a graph on these d basis axes: every point in S joins all axes on which it has nonzero coordinate. Write W=W_1⊕…⊕W_c for the resulting component subspaces.

For any fixed compatible transcript, the difference between two possible matrices is an endomorphism that acts by one scalar independently on each W_i and is unconstrained on a complement of W. Indeed, zero motion at the basis points makes the restriction to W diagonal, and a supported vector is an eigenvector iff the participating diagonal entries agree. The arbitrary columns outside W and the c independent scalars contribute exactly
```
r(r−d)+c−1
```
hidden dimensions after global scalars are removed. This formula also applies to S empty with d=c=0.

For an unread P outside W, every one of the q^(r−1) motions is possible: assign the column of a complement basis vector with representative v directly. For P inside W, let t be the number of components on which v has nonzero projection. Its possible motions form an affine space of dimension t−1, since the t nonzero projections are independent and their sum is v, killed by the quotient. Thus P is determined iff it lies in the projectivization of one W_i. The read closure is intrinsic even though a basis was used to compute it. Joint uncertainty for any target set is the old hidden dimension minus the hidden dimension after adjoining the target set.

## Worst placement of erased parents: all generalized support weights

Write N(d)=(q^d−1)/(q−1). The smallest union support of a k-dimensional space of projective moment fields, for 1≤k≤r²−1, is exactly
```
N(r) − max({0} ∪ {
  N(d−c+1)+c−1 : 1≤c≤d≤r, r(r−d)+c−1 ≥ k
}).
```
Equivalently this is the fewest erased parents which can hide k independent directions.

For the upper bound on common retained zeros, apply the transcript theorem to the entire vanishing set. If the component dimensions are (a_1,…,a_c), the vanishing set has at most ΣN(a_i) points. Convexity, or just moving a unit from a smaller part of size ≥2 to a largest part, maximizes this sum at (d−c+1,1,…,1). For the matching construction take S to be the union of the projective spaces of exactly those component dimensions, embedded in V in direct sum. Its hidden dimension is r(r−d)+c−1: a matrix scalar on each summand fixes every point in the union, and the reverse holds by testing the basis and pairwise sums. Take any k-dimensional subspace of that kernel. The case S empty supplies the value zero. This proves both inequalities.

In rank three the maximum numbers of common zeros for k=1,…,8 are
```
p+2, p+1, p+1, 2, 1, 1, 0, 0.
```
At p=3 the corresponding minimum erasures are **8, 9, 9, 11, 12, 12, 13, 13**. In particular erasing the first eight parents can hide one direction, but not two. The nine-point complement of a projective line can hide three directions at once. A survivor set of p+3 parents always determines the whole field, and p+2 can fail (take a line and an exterior point). This concerns erased parent moments, not a claim about which named physical child switches can be erased.

## Keep the same basis through all integral digits

There is a mixed-precision version when an entire marked basis is retained at depth H. Over R=Z/p^H, compare projective matrix fields Av mod Rv at primitive marked vectors. Differences vanish at the basis, so are diagonal with entries λ_i. A further observed point v at precision h has some unit coordinate v_j. The condition at this point is exactly
```
λ_i − λ_j = 0 mod p^max(0,h−ν_p(v_i))  for each i,
```
using ν_p(0)=∞. In particular an approximately missing coordinate does not simply disappear: it contributes a weaker edge. Add these pivot-star edges for all observations, retaining the maximum precision when there is a duplicate. At digit a let c_a count components of the basis graph using edges of precision at least a.

The entire ambiguity modulo scalar matrices has cardinality
```
p^Σ_{a=1}^H (c_a−1).
```
This follows by taking p-adic digits of each λ_i: each digit is identical throughout each component, independently of the others, then divide by the p^H scalar choices. A requested point at precision h has exactly p^Σ(c_a−c'_a) possible motions, where c'_a counts components after adding its own star. This follows by dividing the original kernel by the augmented kernel and holds simultaneously for a list of requested points. In particular an individual star constraint is forced precisely when its endpoints are already joined at its own precision. All formulas are independent of the unit pivot used: they count the original intrinsic congruence Av∈Rv mod p^h.

Example: in rank three at H=3, observe the basis fully and also (1,p,0) and (0,1,p) fully. The graph is connected at digits 1 and 2 but splits into three at digit 3. A fully read (1,1,1) can have p² different motions, while the same point read only modulo p² is fixed. Thus the component construction survives the integral lift provided the basis is kept, without choosing a new spectral splitting at each digit.

## Exact checks and related proof moves

Row reduction on the projective evaluations over F_3 in rank three tested all 8,192 retained subsets and returned maxima (5,4,4,2,1,1,0,0). Over F_2 in rank four all 32,768 subsets returned (8,7,7,7,4,3,3,3,2,1,1,1,0,0,0). These are checks of the general proof, not its input.

Three archive draws: the [two-cuff erasure problem](https://github.com/eliottcassidy2000/math/commit/491546be5513041480386d7784c42fe56bdc9a46) replaces a binary point-loss condition by incidence geometry, suggesting the whole support-weight ladder here; the [filtered Pisano half-turn](https://github.com/eliottcassidy2000/math/commit/f46283957cc7dabb58d0b1baf7bdad882ec76839) loses a sign only in selected residues, analogous to the unit-pivot condition before assigning edge precision; the [dissociated-branch spread experiment](https://github.com/eliottcassidy2000/math/commit/237582790767ec63bb388d3ff994bf4f28f804de) separates a wide parameter regime from a small residual search, suggesting the finite compression from arbitrary subsets to integer component partitions (the cited experiment itself does not prove its proposed threshold).

No global arithmetic height estimate, projective lift over Z/p² of the whole incidence plane, or absolute shtuka follows from these observer results.
