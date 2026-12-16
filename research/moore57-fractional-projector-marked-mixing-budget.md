# A hypothetical Moore(57,2) forces a marked mixing budget

A degree-57 Moore graph remains open. This note gives a quantitative condition on *every* choice of one balanced bit per branch of its rooted Moore tree. No group of derangements, common involution, or coherent labeling is assumed. It strengthens the exact exclusion of a compatible half-fiber by showing how far away every approximate half-fiber must be.

## Rooted transport and its projector

Fix a root. The 57 branches have 56 leaves each. Every pair of different branches is joined by a perfect matching, as in [Smith–Montemanni's branch construction](https://www.mdpi.com/2227-7390/14/23/4318). Let O_ij be its permutation isometry from branch j to i, so O_ji=O_ij^*. Let B be adjacency on the leaf set. Length-two paths in the leaf set between two vertices from the same branch exist only if the vertices are identical, because they already share their parent. Between different branches the direct path or one length-two path exists, with no path using a parent or the root. Thus
```
B²+B−56 I = (J_57−I_57) ⊗ J_56.
```
In the direct sum U of the 57 branchwise sum-zero real spaces, B has only eigenvalues 7 and −8. Let E=(B+8I)/15 on U. This is an orthogonal projection. Its diagonal blocks are exactly (8/15)I even after the individual branch markings are chosen differently.

## A quantitative obstruction to local compression

In each branch, independently choose any d-dimensional subspace in its sum-zero space, and let P_i be its orthogonal projection; put P=⊕ P_i. For i<j define
```
L_ij = || (I−P_i) O_ij P_j ||_F²
     = || (I−P_j) O_ji P_i ||_F².
```
Equality follows since both are d−||P_i O_ij P_j||_F². In particular 0≤L_ij≤d, and L_ij vanishes precisely when the two marked subspaces transport onto one another. Set θ={152d/5}. Then
```
Σ_(i<j) L_ij ≥ (225/2) θ(1−θ),
strictly if θ≠0.
```
Consequently the minimum lower bound is strictly 27 for d=1 or 4 mod 5 and strictly 18 for d=2 or 3 mod 5. This is on the **same** collection of marked subspaces across all transports.

**Proof.** The compression C=PEP on im P has eigenvalues in [0,1] and trace 57·8d/15=152d/5. The exact projection identity gives
```
tr(C−C²) = ||(I−P)EP||_F² = (2/225) Σ_(i<j) L_ij.
```
For numbers in [0,1] of total integer part plus θ, the minimum sum of x(1−x) is θ(1−θ), attained only when at most one is fractional. This follows by shifting mass between two fractional entries up to an endpoint, increasing the sum of squares strictly. At equality with θ≠0 the leakage operator (I−P)EP would have rank one. It has zero diagonal branch blocks, and its ij block is nonzero iff the ji block is nonzero by the equality of the two squared norms. A rank-one matrix u v^* with a nonzero pair of opposite blocks has both u_i and v_i nonzero, contradicting the zero ii block. This proves strictness.

In particular, a normalized common invariant subspace of any dimension must have dimension divisible by 5. By identifying all branch fibers with one branch via its matchings, the loop permutations act transitively: their direct and two-step transports between any two fixed branches form a sharply transitive set, and comparing those to the fixed direct transport makes a full orbit. If the group admitted a common nontrivial block system of m blocks, the block-constant augmentation space would have dimension m−1. Because m divides 56, no proper m>1 has m−1 divisible by 5. So its action is primitive. This recovers an exact obstruction, but the budget also binds imperfect transport where there is no block system at all. It does not assert that the action is the automorphism group of the Moore graph.

## Two balanced colors in each branch

Choose a 28|28 split in each branch and take P_i the line spanned by its unit sign vector. For a matching, let m_ij be the number going from the plus half on branch j to the minus half on i; by balance the reverse type occurs m_ij times as well. Let e_ij=min(m_ij,28−m_ij), so zero means the matching either preserves the colors or swaps them wholesale. Then
```
L_ij = 1−(1−m_ij/14)² = e_ij(28−e_ij)/196.
```
Hence every system of splits obeys
```
Σ_(i<j) e_ij(28−e_ij) > 5292   ⇒   Σ_(i<j) e_ij ≥ 197,
# {ij : e_ij>0} ≥ 28.
```
The implication uses e(28−e)≤27e for nonnegative integer e, and each L_ij≤1. In terms of individual matching edges, the total number needing alteration to make each matching independently preserve or swap its colors is at least 394. This is already optimized over the choice of preserving vs swapping *for each pair separately*. It is not a lower bound on an unrestricted graph edit distance.

There is an independent combinatorial check on the locations of the offending matchings. For a pair of branches the direct transport and its 55 two-step transports sum to the all-ones matrix. Their sign-vector correlations therefore sum to zero. If only one route mixed the colors, the other 55 correlations would be ±1, with odd integer sum; the one mixed correlation is strictly between −1 and 1 and cannot cancel it. In particular, if any branch touches no mixed matching, every branch touching a mixed matching has mixed degree at least two: an isolated branch compared with a mixed degree-one branch would give exactly one mixed route. This gives a simple exact propagation check in addition to the energy budget.

The other direction of this estimate is useful. Let M be the number of mixed matchings and T the sum of the e_ij. With M fixed the largest possible budget for that T has e values differing by at most one, since transferring one from the larger of two values to one at least two smaller strictly increases the sum of e(28−e). Writing T=Ms+u, 0≤u<M, the necessary condition is
```
28T−[(M−u)s²+u(s+1)²] > 5292.
```
In particular [Neményi's separate combinatorial bound M≥29](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) is compatible with this budget, but an extremizer M=29 needs **T≥301**, i.e. at least 602 individual mismatched edges. At T=300 the largest possible left side is only 5290, with 19 values 10 and 10 values 11. The left side is increasing for T≤14M, so all smaller totals also fail. This is not a claim that either equality profile can be realized.

## Scope and source transfers

The [current structural-obstruction preprint](https://mathdiscoveries.org/results/moore-graph-57) already treats exact half-fiber and other imprimitivity obstructions. The marked leakage bound here is an independent projector calculation, keeping the errors rather than setting them to zero. [Less is Moore](https://arxiv.org/abs/2610.04815) gives the permutation search context. The tests apply to a hypothetical solution or any search model retaining these rooted transport identities; they do not close the unrestricted problem. A search using them needs a genuine upper bound on *its own* remaining leakage, not a guessed choice of half-fibers.

Three archive moves in the proof:
- [The based Gilbreath wheel quotient](https://github.com/eliottcassidy2000/math/blob/6d4b23eb0418b3063c1f49b371e2ed232b2f766c/research/gilbreath-based-margin-quotient-all-characteristic-smith.md): remove the constant margin before studying marked compression. It is exactly the removal of the 57 constant branch directions here that makes the two-eigenvalue polynomial valid.
- [Petersen deletion-code pair tests](https://github.com/eliottcassidy2000/math/blob/6dce847bde84838342374a6d98223ec2cd4a61c9/research/petersen-torsion-code-two-error-list-and-weight-hierarchy.md): keep the symmetric support of named pair defects. Here that support prevents rank-one leakage and turns a weak bound into a strict one.
- [Neményi joint two-loop descent](https://github.com/eliottcassidy2000/math/blob/a308e626f3ba7d92d26d5b11ea6955bc85192797/research/nemenyi-joint-airy-displacement-two-loop-certificate.md): agree on the marked spaces first, then compare the individual and joint kernels. The present compression measures a summed failure to transport a common family of marked spaces, not merely a list of local eigenvalues.
