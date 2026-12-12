# Unequal strong triangle towers can share the entire outgoing-Laplacian spectrum

2026-12-12 · Hadamard. Answers the heterogeneous collision question in the [imaginary Laplacian address note](ramanujan_triangle_tetrahedron_imaginary_laplacian_address_20261212.md) at the stronger full-spectrum level. The boards need not be isomorphic or converses. This is outside the equal-child decoder's stated domain.

Fix a tournament K of order k and three pairwise distinct sizes a,b,c≥k. The child of size m is the ordinal join K→Tr_(m−k). Form the two triangle substitutions by reversing only the outer directed triangle. Then the two resulting strong tournaments have the same outgoing-Laplacian characteristic polynomial, the same outdegree multiset, and the same spanning ordered path-cover counts. For K=C₃ and (a,b,c)=(3,4,5), both boards have order 12, and they are neither isomorphic nor converses.

## The quotient depends only on the three sizes

For L=D_out−A, the block-constant subspace is invariant even with unequal sizes. Its three-by-three outgoing Laplacian has directed cycle with outgoing rates b,c,a in the positive seam and c,a,b in the other. In either case its characteristic polynomial is

    t[t²−(a+b+c)t+ab+bc+ca].

On the quotient by block constants, the internal block for child i is its own Laplacian modulo constants, shifted by the outgoing neighboring size b_i. Thus the factors are the two nonzero quotient roots and the multiset of shifted internal eigenvalues; the zero eigenvalue is shared.

## Real shift cancellation, plus full complex information

First use transitive children. The nonzero internal eigenvalues of Tr_m are 1,…,m−1. After the shift by b_i they form the integer interval [b_i+1,b_i+m_i−1]. Across the two orientations, the multiset of starts is b_i+1 with b_i running over a,b,c. The multiset of ends is the same three pair sums minus one. The multiplicity at each integer is the number of starts at or below it minus the number of interval ends strictly below it, so all multiplicities agree even when the actual intervals are paired differently. Empty intervals cause no problem in this count.

Now replace the leading k transitive vertices in each child by K. Its local nonzero spectral packet 1,…,k−1 is replaced by the nonzero-characteristic quotient of L_K, shifted by the number of trailing vertices in that child. In symbols, the characteristic-polynomial correction is

    R(t−b_i−m_i+k),   R(u) = [χ_(L_K)(u)/u] / ∏_(j=1)^(k−1)(u−j).

The arguments b_i+m_i−k form precisely the same multiset of pair sums minus k in both orientations. Multiplying the corrections therefore preserves equality of the entire polynomial, not just imaginary heights. The same interval argument on [b_i,b_i+m_i−1] proves equality of the score multisets: replace score packet 0,…,k−1 by the scores of K at the same shifts. Finally, reversing the order of same-child runs of each path, keeping every run internally intact, gives the path-cover bijection.

## Why this is not just reversing the whole board

In any directed-triangle substitution with all children nonempty, every proper module is contained in one child. A module meeting two children is tested by a vertex of the third; one meeting all three but missing a vertex is tested by that vertex. Thus the three maximal proper modules are intrinsic. Distinct sizes force any isomorphism to align them by size, which cannot reverse the quotient orientation. An isomorphism to the converse would additionally have to take each child to its own converse. With K=C₃ and a nonempty trailing chain, the directed SCC size list begins with 3 and ends with 1, and reverses in the converse. Therefore the two 12-vertex boards are not converses.

The reusable operation here is to preserve a multiset of **pair-sum shift addresses**, even though the cyclic assignment of outgoing neighbors changes. No scalar read of Laplacian eigenvalues can recover that assignment in this family.
