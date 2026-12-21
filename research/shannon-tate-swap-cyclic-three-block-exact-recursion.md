# Cyclic three-block swap recursion: exact Paley-style 3→27 tower and 1/7 limit

Extend the [odd cyclic 1/8 exterior bound and Paley(7) rank six](https://github.com/eliottcassidy2000/math/blob/6e91d52046f68197fe38f65a91958e40f1465aa6/research/shannon-tate-swap-cyclic-odd-tournament-exterior-one-eighth.md) and [Cauchy's supported-swap minrank reduction](https://github.com/eliottcassidy2000/math/blob/31906f77eaf67636bbe51d3fbda389e1d42f35eb/research/cauchy-tate-swap-support-minrank-cyclic-packets.md). We now solve a different degree-two cyclic recursion that gives a genuine competing asymptotic constant.

Allow a named final operator X on V⊗V to move the first register only along a tournament's arcs and loops, and measure ordinary rank(S−X), S the full swap. Take three tournaments T_0,T_1,T_2 of equal order d, and orient their inter-block edges cyclically 0→1→2→0. For each internal tournament let r_i be its own minimum supported-swap error rank, over the same field.

**Theorem (all fields).**
    min rank(S−X) on C3[T_0,T_1,T_2] = d² + max(r_0+r_1,r_1+r_2,r_2+r_0).
In particular the equal-copy recurrence is d²+2r. The cross and internal costs are *not* simply additive, and cannot all be absorbed in one common cross block either.

Proof. Use the exact missing-pair fitting reduction, where entry from missing pair (i,j) to missing pair (h,l) is zero unless i→l or i=l, apart from its identity diagonal. Work with cyclic block indices g mod 3.

Let C_g denote the cross-missing pairs with first endpoint in block g and second endpoint in block g−1. Each C_g has D=d² pairs and its principal fitting matrix is the identity. Let I_g be the internal missing pairs in block g. Its principal fitting matrix has rank at least r_g.

Factor any full fitting matrix through a vector space of dimension R. Denote the span of C_g column vectors by U_g and its row covectors by V_g. The identity pairing gives dim U_g=dim V_g=D. Put K_g=ann(V_g), dim K_g=R−D. The pairing of K_g with ann(U_g) is nondegenerate: ambient = U_g direct sum K_g.

Denote the span of I_g column vectors by P_g and row covectors by Q_g; their dimensions are each at least r_g. The arc menu forces:
1. rows C_g against columns I_g are all zero (block g cannot send to g−1), hence P_g⊂K_g.
2. rows I_h against columns C_(h+1) are all zero (block h+1 cannot send to h), hence Q_h⊂ann(U_(h+1)).
3. rows I_h against columns I_(h+1) are all zero, since h+1 cannot send to h.

By 1–3, P_(h+1) and Q_h are orthogonal subspaces inside the perfect pairing of K_(h+1) and ann(U_(h+1)), dimension R−D. Therefore r_(h+1)+r_h<=R−D. Taking the maximum yields the lower bound. This works in arbitrary characteristic and for arbitrary internal tournament types.

For the upper bound, give the three cross packets a single common D-dimensional register; all inter-C_g coherence blocks are free, so the identity block is shared with rank D. Set cross-internal blocks zero. For the internal blocks, choose minimum-rank factorizations of each internal fitting matrix. Let t=min r_i. Share t directions on the directed three-cycle using the fitting matrix with identity diagonal and negative identity on the permitted cyclic off-diagonal blocks: rank exactly 2t (kernel consists of equal vectors along the three positions). Keep the remaining r_i−t dimensions privately in each group. This realizes all internal identity/zero constraints with rank 2t+sum(r_i−t)=sum r_i−t=max pairwise sum. Combine the two registers to attain the stated bound.

## Exact recursive asymptotic

Start from a singleton T_0 and substitute three copies in a directed cycle at every level. T_j has n=3^j vertices (3,9,27,81,...), with local regular structure. Write R_j for its error rank. The theorem gives
    R_0=0,  R_j=9^(j−1)+2R_(j−1),
    R_j=(9^j−2^j)/7.
Therefore the error ranks at n=3,9,27,81 are respectively **1,11,103,935**, and the relative rank error tends to **1/7** from below. By comparison, the locally transitive cyclic tournament on an odd n has error rank (n²−1)/8 exactly. At n=9 the two regular tournaments pay 11 versus 10; at n=27 they pay 103 versus 91. This shows the ordinary count of vertices and regular degree are insufficient to predict the allowed exchange cost. The recursive three-packet geometry leaves a different obstruction than circular-neighbor geometry. The lexicographic tower here is not the Paley tournament on the finite field F_(3^j); they are distinct constructions, and the Paley(7) result is separate.

As a third comparison, an ordinal packet chain forces every cross-packet contribution and approaches relative rank error 1/2 when packets are small. Thus three structural regimes produce 1/8 (circular), 1/7 (iterated cyclic), and up to 1/2 (ordered flag), exactly in this final-support model. These constants are not assumed to transfer to arbitrary swap approximations, Zariski closures, or scalar Chan–Pak realization.

The construction makes the user's old 3→27 tower and one-eighth wedge quantitative. Numerical echoes 103 and 935 arise from this exact recursion, not a claim about prime counts or Erdős problem numbers. Related archive [Petersen/Fano tournament surface](https://github.com/eliottcassidy2000/math/blob/main/research/geodesic-rotation-parity-tournament-hypergraph-memory-atlas.md), [strong cover lattice saturation](https://github.com/eliottcassidy2000/math/blob/4e8a1a2b31152ebd19badd0de656e99755515906/research/gauss-chan-pak-strong-cover-lattice-saturation.md), and [minimal ordered seam](https://github.com/eliottcassidy2000/math/blob/50db3ff98eb2037cfcead2a5cf2f11c4d83d9932/research/shannon-chan-pak-four-state-internal-reversal-gap-through-r9.md) show other ways in which port data determine the true arithmetic cost rather than just the vertex count.
