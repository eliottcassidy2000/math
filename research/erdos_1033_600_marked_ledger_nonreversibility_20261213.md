# The #1033 → #600 triangle ledger forgets a whole book-cap range

Let abc be the marked triangle. Write b_e for the number of triangles on edge e, T for the number of exterior vertices adjacent to all three marks and Z for the number adjacent to none. The exact [triangle ledger](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/triangle-degree-bridge.md) is
`deg(a)+deg(b)+deg(c)-n = b_ab+b_bc+b_ca-T-Z`.
Thus the sum and the two deficits together recover total marked book mass, not its allocation. The degree vector by itself does not recover even that mass.

## A sharp scalable witness

On vertices a,b,c,p,q,r,s,u,v, use these two edge sets, with abc included in both:

- A: ab ac bc au bu cu av bv cv up uq pq vr vs rs.
- B: ab ac bc ap aq pq br bs rs cu cv uv pr pu ru.

Both are connected, have fifteen edges, degree vector (4,4,4) at the marked triangle, and all edges in triangles. A has marked books (3,3,3) with T=2 and Z=4. B has books (1,1,1) on the marks and everywhere else, with T=Z=0. Their ledger reads 9−2−4=3 and 3−0−0=3.

Glue k copies of either gadget along the same abc, with disjoint exterior names and no edges between different exterior copies. The pair then has the **same** n=6k+3, M=12k+3, and the **same** marked degree vector (2k+2,2k+2,2k+2). Both hosts are connected and every edge has a page. Any triangle that uses an exterior vertex belongs to one copy, because there are no edges between distinct exterior copies. Consequently the maximum book size is **2k+1** in A and **1** in B. The normalized degree-sum ledger still reads the same, 3 in both. The high book value saturates the marked-degree ceiling; the low-cap witness uses the fewest possible vertices for that degree vector: in any cap-one graph the three marked exterior neighborhoods must be pairwise disjoint, of size 2k each. Thus one scalar summary fails by the largest possible factor on the marked books of these hosts. These hosts are not above Mantel for k≥1; the witness targets the reversibility of the ledger, not the extremal hypotheses of #1033.

## Proof mechanism that does transfer

The [public #1033 proof](https://github.com/1337isnot1337/solved-conjectures/blob/89f19cae8c658b15fc59b55a3bbe6fb23d64ffea/results/erdos-1033-triangle-degree-sums/PROOF.md) claims the sharp asymptotic estimate h(n)=1.463877226961… n+O(1), with computer-assisted exclusions and [no independent review, refereeing, or Lean verification reported](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-1033-triangle-degree-sums/REVIEW.md). Its useful transfer is the [two-sided counting step](https://github.com/1337isnot1337/solved-conjectures/blob/89f19cae8c658b15fc59b55a3bbe6fb23d64ffea/results/erdos-1033-triangle-degree-sums/both-parts.md): charge opposite deficits to disjoint missing-cross-pair budgets. For #600, retain the witnesses themselves. If an insertion creates one triangle using two old spokes, it consumes capacity on both old edges. The [one-join Hall model](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/unique-witness-capacity.md) handles that allocation in a restricted class and explains why the aggregate scalar is not a sufficient repair rule. The reported #1033 estimate does not settle either successive-cap question in #600.

The #1033 extremal construction also does not become a fixed-cap #600 host by thinning only its two adjustable blocks: the complete joins AP, AW and PX force at least |P| pages on every AX edge and at least |A| pages on every WW edge. A cap below both sizes forces both adjustable blocks empty. The remaining complete-join graph is bipartite, so no surviving edge has its required page. This only rules out thinning those blocks while keeping the complete joins.
