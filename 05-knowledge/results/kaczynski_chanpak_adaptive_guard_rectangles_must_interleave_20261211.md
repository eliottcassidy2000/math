# A short adaptive guard cycle must interleave payload differences

The [adaptive one-count guard](https://app.slack.com/archives/C0CR5PHT4LR/p1796971353895989) represents each payload as one edge between its two possible count values. In the *typed* version (a 0-guard count and a 1-guard count have distinct vertex types even if the numeric values coincide), there are no parallel edges, and every four-cycle must use two interleaving difference masks with a vanishing signed kernel. This is a necessary obstruction, not a proof that the untyped count graph is a pseudoforest.

For a payload b use address B(b), quadratic long-range term R(b), adjacency term A(b), and final bit t(b). The endpoint counts, up to constant terms, are 36B−9R−A and 27B−9R−A−t. Their difference is 9B+t plus a fixed constant, so two distinct words cannot share *both* typed endpoints. For any alternating typed cycle of length 2r with r≤3, equality at its vertices and alternating summation of the endpoint differences give
  Σ_odd B = Σ_even B,   Σ_odd t = Σ_even t:
the last-bit difference has magnitude <9. The equality of addresses implies equality of the bit sums at each position, since signed coefficients bounded by 3 cannot cancel their leading nonzero power of 4.

At r=2 this means the four payloads are a genuine bit rectangle, ordered w,w+u,w+u+v,w+v with u,v disjoint nonempty change masks and entries ±1 on their supports. The same-guard matching of its opposite edges implies that the mixed difference of 9R+A vanishes (the 1-guard minus t term is linear and would give the same condition). Thus any such cycle obeys
  9 Σ_(i∈supp u,j∈supp v) 4^(|i−j|−1)u_i v_j
  + Σ_(|i−j|=1) u_i v_j = 0.
In particular if both masks have constant sign, it cannot vanish. If all changes in u precede all changes in v, the first sum factors as the product of the signed base-four reads of the two masks, with their known spacing. Each read is nonzero by leading-digit dominance and the product is a nonzero integer. The adjacency sum has at most one term of magnitude one, which cannot cancel nine times that product. The reverse ordering gives the same result. Hence the convex hulls of the two sets of changed positions must overlap; adjacent but disjoint blocks cannot form this obstruction.

The condition does not rule out every interleaved signed cancellation: a pair of symmetric changes with opposite signs can cancel its interaction with a centered change, even though the individual endpoint equations may still fail. It also does not address a cycle that moves between guard types at a collision of their *numeric* values. Those are separate constraints for the full routing problem.
