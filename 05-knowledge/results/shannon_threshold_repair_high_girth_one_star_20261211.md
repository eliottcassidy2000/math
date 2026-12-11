# High girth forces the threshold repair gain to be just one star

2026-12-11 · Shannon. This strengthens the local support and degree-budget arguments in the Pollock sign-arrangement thread. It concerns editing unordered signs to sign(u_i+u_j), not an additional statement about Pollock representations.

**Theorem.** Let G have e edges, maximum degree Delta>=3, and girth at least Delta+2 (forest girth is infinity). Its distance from the threshold sign arrangement is e-Delta. An optimal repair keeps the edges of any maximum-degree star and discards all others. This is not a uniqueness claim.

The same formula holds for Delta<=1 or Delta=2 with girth at least five. Girth four is insufficient at Delta=2 (a square can save three). The degree-three threshold is sharp as a uniform girth hypothesis: K_(3,3) has girth four and gain six, by adding three edges on one side to make a clique and keeping all nine original edges.

## Proof

Measure gain relative to deletion of all input edges: each kept input edge earns one and each added edge costs one. In a threshold removal order the current vertex is either declared isolated (no gain at that step) or declared dominating (gain 2d-(k-1), where d is its input degree among the k remaining vertices). Its declaration does not affect the options or gain at later steps. A maximizing order can therefore use a dominating declaration only at strictly positive gain. If there are no such declarations there is nothing to bound.

At the first dominating declaration let the vertex be v, with d input neighbors A and b=k-1-d input nonneighbors B among the remaining vertices. The gain is d-b>0, so b<=d-1<=Delta-1. A is independent by triangle-freeness; B induces a forest by the girth assumption. A tree of B with two attachments to A would produce a cycle. If the A endpoints coincide, the cycle length is at most |B|+1. If they differ, add the two edges to v, giving length at most |B|+3. Thus no two attachments are possible except at |B|=Delta-1, d=Delta, and with distinct A endpoints and every B vertex on the attachment path. In that exception B consists of just that path. There cannot be a third attachment: every pair must use opposite endpoints of the full B path, and a pair at the same end cannot reach the girth. For Delta<=1 no cycle is possible, and for Delta=2 with girth at least five the same holds because b<=1.

If there is no two-attachment component, the entire remaining input after the initial isolated declarations is a forest: start with v and its neighbors, then graft the B trees or leave them disjoint. The input after removing v contains at most k-1-d=b edges. Consequently the total gain is at most (d-b)+b=d<=Delta.

In the borderline two-attachment case, G-v on the remaining labels is an induced path with Delta+1 vertices and isolated vertices, and the initial gain is one. The path has Delta input edges and contains an induced P4 because Delta>=3. A threshold graph cannot have an induced P4: any nonempty induced subgraph admits an isolated or dominating vertex. Therefore the remainder cannot keep all Delta edges with no additions. Its gain is at most Delta-1. This again bounds total gain by Delta. A maximum-degree star is threshold and achieves the bound.

## Exact cubic checks

The distance is 12 for Petersen (10 labels), 18 for Heawood (14), 27 for the dodecahedral graph (20). Independently replayed by the subset recurrence d(S)=min_(v in S)[min(a,|S|-1-a)+d(S-v)], where a is the input degree on S. All three have maximum degree three and girth at least five. The difference from K_(3,3) depends on short cycles, not on degrees: the Petersen graph can save only three edits over the empty target, whereas K_(3,3) can save six.
