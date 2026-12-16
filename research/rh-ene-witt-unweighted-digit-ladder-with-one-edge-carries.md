# Unweighted phase tournaments for Witt carries, with one physical edge per digit increment

Le Blanc's *The eñe product and the Riemann hypothesis*, hexagon:2612.02867v1, §§1–2, uses full Witt coefficients at the digit prime because the characteristic-p logarithmic derivative erases carries. [Euler's tournament translation](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md) uses marked cycles with weighted edges. Here the retained graph has only unweighted arcs, and changing a single p-adic digit by one, without propagation, changes exactly one tournament arc. The attached PDF is Le Blanc's hexagon preprint, not the unrelated arXiv paper of the same numerical identifier.

## The uniform graph

Fix b≥2, k≥1, L=2k+3. Let a∈{0,...,b^k−1}, read its k base-b digits d_1 through d_k from most significant to least. Use an acyclic ladder with main states X_i and Y_i, 0≤i≤k, where the path multiplicities are (x_i,1). Initially place just one edge s→Y_0, so (x_0,1)=(0,1).

Transition i−1 to i through one intermediate layer:
- b separate intermediates carry paths from X_(i−1) to X_i, giving multiplication by b.
- One intermediate carries Y_(i−1) to Y_i.
- b−1 separate digit intermediates each have an arc to X_i. Include the arc from Y_(i−1) to just the first d_i of these intermediates.

This gives x_i=b x_(i−1)+d_i. Add X_k→t. Every s-to-t path has length L−1 and there are a. Replace one return edge t→s by a chain of length 1+L(j−1). Then every directed cycle has length Lj, uses s, and there are a. All retained arcs go forward one phase modulo L, and there are no loops or antiparallel pairs. Define the **physical tournament** on these same vertices by orienting an unordered pair in consecutive phases forward iff its arc is retained and backward otherwise. Orient all other comparisons in a fixed order. The marked read uses exactly those arcs oriented one phase forward. This convention is unambiguous because L≥5.

If M is the marked unweighted adjacency, the determinant identity is exact over the integers:

    det(I−zM) = 1−a z^(Lj).

Indeed all nontrivial cycles share s, so no two can occur in a determinant permutation. Counts of cycles agree with counts of forward paths. Incrementing one digit d_i<b−1 changes precisely the applicable tap arc at Y_(i−1); it is a single physical reversal, independent of j.

Disjoint unions of these masked blocks realize all factors 1−a_j t^j, j≤D, simultaneously in a single phase-colored tournament, at a cost of O(bkD+kD²) vertices and without unary replication by a_j. Complete cross-block comparisons so that there are no retained arcs between blocks. The factor degrees are read in t=z^L. In particular the entire family of truncated series over Z/p^k can use one fixed carrier and only its digit-tap orientations vary. The binary choice b=2 represents residues below p^k with k replaced by ceil(k log₂ p), while b=p makes the p-adic digit itself a single tap bank.

## Products preserve the same phase and the carry

For a phase-colored mask, its L-step return R_0 on phase zero counts ordinary walks. The block determinant identity is det(I−zM)=det(I−z^L R_0). One proof is by the integer trace identity tr(M^(Lr))=L tr(R_0^r) and tr(M^m)=0 otherwise, using cyclic invariance of the trace for rectangular phase maps. The determinant identity then follows in Q[[z]] by logarithmic differentiation, hence over Z and after base change. In the synchronized product retain pairs of vertices in the **same** phase, and require both projected arcs to advance. Its phase-zero return is R_0⊗R'_0, so its compressed determinant is exactly the eñe product. Disjoint ordered unions give ordinary product of compressed determinants.

This works even if p divides L: form the integral return or compressed determinant first. Differentiating in z modulo p and then trying to divide away the clock would create a fake loss.

For b=p take a single Euler factor at degree j with v_p(j)=h≥1, and change a_j by p^(k−min(k,h)) within the valid digit range, without a digit carry. This flips exactly one tournament arc, changes a genuine compressed coefficient, and changes no ghost modulo p^k. To see the last assertion directly, the only possibly affected ghost indices n are multiples of j, with difference j(a_new^(n/j)−a_old^(n/j)); the inner difference is divisible by the changed place value and j supplies the remaining valuation. For a_j=0 and a_new equal to this place value, this gives one-edge witnesses at every invisible degree, including when j has arbitrarily large valuation.

The phase mark is essential for these determinant identities. For a full unweighted tournament adjacency over Z, a vanishing cubic trace means no directed triangle, hence the tournament is transitive and all nonconstant determinant coefficients vanish. One cannot realize a lone delayed coefficient by throwing away the phase filter. This is a different read from the [unmarked triangle comparison for the real prime-area sign](https://github.com/eliottcassidy2000/math/blob/9d19491e4684be7caa10a00b47b3ca9b73979e48/research/rh-unweighted-tournament-two-triangle-counts.md) and does not transfer the fixed H and J or the height comparison of Le Blanc's Theorem 4.8. It gives a checkable integral model specifically for the carry and synchronized product.
