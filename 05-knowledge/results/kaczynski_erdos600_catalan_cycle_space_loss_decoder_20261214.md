# Exact Catalan chart losses from the signed cycle space

[Gauss's weighted allocation theorem](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) handles regular hosts with fractional perfect matchings and disjoint cycles. The [marked deletion theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/68e10eb507ad95761d76a378fbdee71553dd7291) solves zero loss or the number of loose charts via component imbalance. One can instead compute the exact **physical weighted loss table** for arbitrary hosts of small cycle rank, including arbitrary trees attached to odd cycles. The number of residual checks is one smaller for each nonbipartite component: an odd cycle is a decoder, not just another constraint.

Use the same deep, flexible marked chart model, normalized mod odd p=2k+1 (not required prime). The residue objective is

    minimize Σ_edges ℓ(b_e),    b_uv = r_u+r_v,    Σ_vertices r_v=W  (mod p),

where ℓ(0)=0 is nonnegative and subadditive. Actual widths can be chosen sufficiently near the common large mass scale for any prescribed residues, as in Gauss's flexible model. No claim is made for narrow boxes or unrestricted Erdős #600.

## Forest reconstruction and the number of residual checks

Root a spanning tree in each component. With root label t, the tree reconstructs every vertex by the recurrence r_child=b_edge−r_parent. In particular each r_v is a signed copy of t plus a linear function of the tree edge labels. For a chord uv:

- If the tree parities of u and v differ, the root term cancels and the chord gives a linear check on edge labels.
- If their parities agree, the root enters with coefficient ±2. In a nonbipartite component choose one such chord. Since p is odd, solve for the root label using that chord, then use every other chord as a check.

Let β=|E|−|V|+#components and o=#nonbipartite components. There are exactly β−o checks in this construction. They are independent as direct constraints on the labels of the unchosen chords, each with its own coefficient one. In a bipartite component, the root remains free; its coefficient in the total mass is the signed shore imbalance A_j. If g=gcd(p,A_1,A_2,…), or g=p when there are no bipartite components, the free roots can absorb precisely the multiples of g. Consequently, after substitution the total-mass condition is just one additional linear equation modulo g.

Thus entirely on edges the feasible label set has the form

    Σ_e h_e b_e = (0,…,0,W mod g)  in  (Z/p)^(β−o) × Z/g,

where h_e are computed by the tree recurrences. This is an equivalence, not a relaxation: solving those equations lets one reconstruct the fixed odd roots, choose the free bipartite roots by the gcd condition, and recover all vertex residues. In particular zero loss, when ℓ has no nonzero zero, occurs exactly for W≡0 mod g, reproducing the older imbalance test.

## Exact min-plus decoder and support compression

Initialize cost zero at group element zero and infinity elsewhere. Read each edge e, advancing the state by h_e b at cost ℓ(b) for each b∈Z/p; keep the cheapest cost for each state. This dynamic program has g p^(β−o) states, and costs O(|E| g p^(β−o+1)) elementary transitions, plus polynomial preprocessing. Backtracking returns the actual residues and hence flexible widths. If two edges have the same column h_e, they may be merged for optimization: replace their labels by their sum on one edge and zero on the other, without changing the state or increasing cost by subadditivity. Columns h_e=0 need no nonzero label. This yields an optimal marked certificate with at most g p^(β−o)−1 different nonzero column types, regardless of the number of edges.

In particular forests and odd-unicyclic components give a single cyclic min-plus calculation after quotienting the free bipartite masses. Even-unicyclic components each add one residual check, because no chord fixes the root there. This is the exact algebraic distinction between the two cycle parities.

## An odd-cycle example outside the regular formulas

Attach two leaves at the same vertex of a 5-cycle, so the shore host is triangle-free and odd-unicyclic. The coefficients in the total-mass equation on edge labels are 1 on the two leaf edges, −1/2 on alternating cycle edges (including both edges at the attachment), and 3/2 on the other two cycle edges. Indeed the coefficient vector is determined by the condition that its incident sums at every vertex are one: leaves force 1, the cycle attachment then requires −1 from the cycle, and all other cycle vertices require 1. Dividing by two is legitimate at odd p. Grouping identical columns, the exact answer is therefore

    min { ℓ(x)+ℓ(y)+ℓ(z) : x−y/2+3z/2=W mod p }.

This is not generally the one-exceptional-vertex cost ℓ(W): for the test subadditive table ℓ(s)=the least nonnegative residue mod 7 and W=3, the choice y=1 costs 1 and is optimal, whereas putting the whole residue on a minimum-degree vertex costs 3. This test table illustrates the combinatorial distinction, not an identification of the actual Catalan loss table with that test table. It keeps exactly the charge carried by the odd seam and the appended leaves.

The unresolved step for Erdős #600 is still to justify the marked thick-fibre host and flexible width distribution for unrestricted extremizers. The decoder optimizes actual local edge losses only after those model assumptions hold.
