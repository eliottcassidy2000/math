# Degree-57 Moore graphs need at least 30 broken balanced two-block matchings

Suppose a degree-57, diameter-two Moore graph exists. Choose a root, and independently split the 56 leaves of each of its 57 branches into two equal parts. A branch matching is called broken if it neither preserves nor swaps the two whole parts. Then **at least 30 matchings must be broken**. Both equality cases of the [previous 29-seam bound](https://github.com/eliottcassidy2000/math/blob/bf9f7c51663c0c8faa7ff72e69d99ac1a5927e7c/research/moore57-approximate-block-systems-29-broken-matchings.md) are impossible for balanced two-block partitions. This does not assume the graph admits any automorphism and does not disprove its existence.

## Compression and leakage

On the sum of the 57 branch slot-contrast spaces, write the symmetric leaf adjacency as M. The named Moore paths give M²+M=56I there. Each partition defines a unit sign vector w_i in the contrast space of branch i. Take W=span(w_i). Write A for the W-to-W compression and K for the W-to-W-perpendicular block. Then
`A²+A+L=56I,   L=KᵀK,   AL=LA.`
A is symmetric, its diagonal is zero, and a clean seam ij gives A_ij=±1 and K_ji=K_ij=0 (here K_ji maps the i-th one-dimensional line into the j-th orthogonal block). At a broken seam both perpendicular vectors are nonzero and their squared norms coincide, h_ij=1−A_ij², since the original maps in the two directions are mutually inverse permutations. Also A has all Rayleigh quotients in [−8,7]. If i is an entirely clean branch, K e_i=0, and the displayed equation gives K A e_i=0 as well: L A e_i=A L e_i=0.

## The 29-affected-branches case

The older theorem says that at exactly 29 broken matchings the first possibility is a disjoint union of cycles on 29 affected branches, with 28 clean branches. There is an odd cycle C, of length l≥3. On its coordinate span the homogeneous equation Kx=0 has a one-dimensional kernel. Indeed at each vertex of the cycle the equation gives a relation between the two neighboring coordinates, with both vector coefficients nonzero. A nonzero solution exists: restrict A e_i for any clean branch i to C. Its coordinates there are all ±1, and restriction preserves Kx=0 because columns on distinct defect components map to disjoint blocks. The relations determine every coordinate from any one along the two-step walk, which is connected for odd l.

Let x be a unit vector on this kernel line, supported on C. For **every** clean i the restriction of A e_i to C is one of the two sign vectors spanning the line; hence |(Ax)_i|=√l. But Kx=0 implies
`28l ≤ ||Ax||² = 56−<x,Ax> ≤ 64, `
a contradiction for l≥3. The same argument on a single parity class of an even cycle rules out lengths ≥6 in any such 28-clean profile, though the odd cycle already suffices here.

## The all-57-affected-branches case

The second possibility is a path u–w–v plus 27 disjoint pairs. Put x=h_uw, y=h_vw, both positive. Outside the endpoints u,v, L is diagonal: two distinct columns of K can overlap in an orthogonal branch block only when they share a broken neighbor, and this happens only for the two endpoints. L_ww=x+y by reciprocal leakage. The endpoint principal block R is PSD with diagonal x,y, hence trace x+y.

Take a branch i in one of the isolated broken pairs. Its seam to w is clean, so (AL)_iw=(LA)_iw gives L_ii=L_ww=x+y. Its seams to u and v are also clean. The same commutation on columns u,v gives
`(A_iu,A_iv) R = (x+y)(A_iu,A_iv).`
The row vector has both entries ±1 and is nonzero. Since R is PSD of trace x+y, its other eigenvalue is zero. Every other branch has L_ii>0, because every branch is affected. It follows that ker L is a one-dimensional line supported on u,v. Commutation makes it A-invariant. The two endpoints have no diagonal A entries and their mutual seam is clean, so the Rayleigh quotient on this line has magnitude at most 1. But A²+A=56I on ker L, forcing eigenvalue 7 or −8, impossible.

The proof uses only the branch-path identity and reciprocal leakage; it does not require an endpoint grid or a labeling common to all partitions. It answers the 29-match equality question only for two equal blocks. For more than two blocks, the one-dimensional kernel and the last Rayleigh step need replacement; the 29 boundary or the unrestricted graph are not ruled out by this note. The related [individual-edge mismatch bound](https://github.com/eliottcassidy2000/math/blob/0fb12b89c640b6943efae9e96bb7d28b24025dab/research/moore57-fractional-projector-marked-mixing-budget.md) concerns a different cost and is not needed for this proof.
