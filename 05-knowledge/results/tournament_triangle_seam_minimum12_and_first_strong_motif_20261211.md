# The equal-size triangle seam needs only twelve vertices, with an exact first strong observer

Extend the [seventh-order directed seam](tournament_unequal_triangle_seam_first_visible_motif_seven_20261211.md) and [Gauss's first-strong-observer tower](https://github.com/eliottcassidy2000/math/commit/c20d44b95590f4be8b8fb6d3ae025ab2f3cb0492). If the three children are allowed to be arbitrary tournaments rather than Ramanujan's iterated 3/4 words, **twelve vertices are sufficient and minimal for a nonisomorphic equal-size triangle seam pair**. In one such pair the first directed motif discrepancy is at order seven and the first strongly connected discrepancy is at order eight. The gaps are one and four, respectively. The score multiset and every spanning ordered path-cover total still agree.

## The smallest equal-size host

Take the three order-four children to be the transitive tournament, a directed triangle with a dominating vertex, and the strong order-four tournament. In child order their cyclic triangle and strong four-set vectors are

    C=(0,1,2),   Q=(0,0,1).

Thus det(1,C,Q)=1. All directed motif counts through size six agree by the previous determinant argument: orders one and two are constant across the children, and the two triangle types have vectors in span(1,C). The motif C3→S4 sees the ordered two-block discrepancy at order seven and has gap one. Score multisets agree because outer replacement adds four wins to every vertex. The [run-reversal bijection](https://app.slack.com/archives/C0CR5PHT4LR/p1797031466217379) preserves all the ordered spanning path-cover totals. At smaller common child size m<=3 there are at most two child isomorphism types. Interchanging two isomorphic children reverses the outer triangle, producing an isomorphism. This proves minimality within the equal-size three-block seam model.

## The next order always supplies a strong read under the same hypothesis

Suppose equal-size children have first nonzero pair determinant det(1,v_F,v_G) at total size T, with F,G both strongly connected. Both have size at least three (otherwise their vector is constant), and they are distinct directed types. For a strong motif, contributions in one child are unchanged and contributions in exactly two outer children do not exist. At size <=T every three-child determinant vanishes by the earlier test. At size T+1, wrap F,G and a singleton in an outer directed triangle.

To see that there are no other readings of this motif inside three occupied blocks, note that the maximal proper homogeneous modules of a cyclic three-block tournament are its three blocks. Indeed a module meeting two blocks but not the third is distinguished by any vertex of the third. If it meets all three and misses a vertex, that vertex distinguishes its intersections with the other two blocks. Thus every proper module is within a block, and the blocks themselves are homogeneous. An isomorphism of the wrapped motif therefore identifies the three child types and their cyclic order. They are distinct, even when F and G have the same size. The three-block contribution difference is exactly det(v_F,v_G,m·1)=m det(1,v_F,v_G), where m is the common child size.

For the twelve-vertex example T=7, F=C3 and G=S4, hence the first strong observer at order eight differs by **four** instances (the singleton can come from any of the four vertices of its allotted child). The ordinary seventh-order observer differs by one. This is also an exact minimal strong-observer characterization for any equal-size seam pair satisfying the stated attaining-pair hypothesis, not a claim about arbitrary tournament pairs.
