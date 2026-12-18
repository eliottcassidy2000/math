# Regular graph seam banks: the exact quotient at every density

The [five-flag Petersen bank](https://github.com/eliottcassidy2000/math/blob/73582f25ba87fb67a545ea4b911fbbe0238ed93b/research/project-zeros-five-flag-six-view-integral-gluing-four-bits.md) is the first balanced example of a wider integral phenomenon. This extension concerns the marked edge lattice of a complete graph; it does not assert higher projective triangulations or a new Lean comparison map.

For n≥4 let A be unsigned vertex–edge incidence of K_n and L=ker(A:Z^E→Z^n). Fix 1≤r≤n−2, with nr even. Set g=gcd(r,n−1), a=(n−1)/g and b=r/g. Give an r-regular graph G the primitive centered bank vector

    v_G = a χ_G − b 1.

Then v_G lies in L. Let M be the span of all these banks. With d=n(n−3)/2, the exact quotient is

    L/M ≅ (Z/a)^(d−1).

All regular graphs are not needed: the single permutation orbit of a suitable circulant works. For instance K_5 at r=2 gives four binary bits, K_7 at r=2 gives thirteen ternary digits, and K_13 at r=2 gives 64 cyclic factors of order six. The K_13 defect is simultaneously a 64-bit and a 64-trit defect, not an extra design count.

## Integral proof

Mark one vertex ∞. Restrict y∈L to the edges among the other n−1 vertices. These coordinates sum to zero, and conversely any integer weighting of those edges with zero total extends uniquely to L: put the negative finite vertex sum on its edge to ∞. Thus L identifies with the zero-sum lattice on C(n−1,2) coordinates, of rank d.

Differences of two finite edge coordinates with a common endpoint generate that lattice, since the line graph on the finite edges is connected. The difference e_ij−e_ik lifts to the four-edge switch e_ij−e_ik−e_(∞j)+e_(∞k). These are integral generators, not just a real spanning argument.

When r is even, take the cyclic graph joining each vertex to the r/2 nearest neighbors on either side. The neighbors of the adjacent vertices 0 and 1 agree outside that pair except for one neighbor exclusive to each. Interchanging those labels is therefore exactly one four-edge switch. This holds also when n is even and r=n−2. When r is odd, n is even and the complement degree n−1−r is even; take the complement of the corresponding cyclic graph and the same transposition works with signs reversed. Conjugating by permutations realizes every named switch, with both graphs in one orbit. Centered differences of those graphs are a times the switch, so aL lies in the bank span.

Moreover every bank is the same modulo a and all its coordinates there are −b, a unit. The zero-sum identification shows that the common vector has a unit in any free coordinate obtained by dropping one finite edge. Thus it spans a free direct summand of rank one in L/aL, and the other d−1 coordinates give the claimed quotient. Both the full span and the single-orbit span have this quotient and are equal.

## Sharp repair by physical divided differences

Choose a spanning tree of the finite line graph; its oriented edge differences lift to an integral basis of L. Select a leaf coordinate f of this tree and omit the single tree edge incident to f. The remaining d−1 switches generate the kernel of the f-coordinate. Each switch is a divided difference (v_G−v_H)/a belonging to the same explicit permutation orbit. Since aL is already present and v_G[f] is a unit mod a, the repaired lattice is all L. No smaller number of added generators can work: reduction at any prime dividing a requires d−1 independent new directions. In the balanced case a=2, a single anchor v_G has v_G[f]=±1, so the anchor and the d−1 named divided differences are already a basis, without the rest of the raw banks.

The [marked matrix-halves dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keeps the shared coordinate that makes the switches possible. The [Clebsch line-flag gluing obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/24e26dcbafa2bb215b97171e3048e4189648f983/sources/project-zeros-line-flags-fractional-coloring-clebsch-repair.md) instead asks for positive joint realizations, a stronger and different question than integer generation. The [balanced chord-cap construction](https://github.com/eliottcassidy2000/math/blob/5ce5b6c06278f5f85b42bc27289ae3d78b3d7e5c/research/chorded-cap-cospectral-hamilton-factorial-separation.md) gives a parallel reason to name the individual fibers rather than only aggregate statistics. The exact conclusion here is confined to the edge seam lattice, not Frobenius descent or an actual-prime run estimate.
