# Cycle session 20/223 — 000176: exact local Tseitin width is line-graph treewidth

Start 157, current 176, next 177. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000176-lovasz-schrijver-exponential-length) uses a mobile single violated parity vertex to construct local fake averages. Here is an exact graph-theoretic characterization of the consistency width of those parity marginals, without lifting or an LS proof-length claim.

## Theorem
Let G be a finite connected simple graph with at least one edge. Put one bit x_e on each edge and one charge b_v on each vertex, with odd total charge. A width-q local solution family consists of probability distributions μ_F on every set F of at most q edge variables, consistent under projection, and satisfying every vertex equation whose incident edges all lie in F. Then such a family exists iff

q ≤ tw(L(G)),

where L(G) is the line graph and tw is treewidth (maximum bag size minus one). This is an exact *local-distribution* threshold, not an assertion about all semidefinite or Lovász-Schrijver proof systems.

### Lower direction, explicit single-defect marginals
For any vertex r, the equation system with charge b+δ_r has even total and a nonempty affine solution space, by connectivity. Use the uniform distribution on that space. Its projection to F is uniform on the allowed assignments on F. For every component C of G\F, those assignments satisfy the cut equation

Σ_{e crossing C} x_e = Σ_{v∈C} b_v + 1[r∈C] mod 2.

These are also sufficient: remaining internal variables in each connected component can realize any even residual charge. Thus the projected distributions for defects r and s are identical precisely when r,s are in the same component, and disjoint in support otherwise. The identity concerns the full named marginal, not merely a moment.

Use the [Seymour–Thomas haven/treewidth theorem](https://thomas.math.gatech.edu/PAP/search.pdf) in its nested-component form: treewidth at least q gives a component choice β(F) in L(G)\F for every |F|≤q, nested when F grows. Components of that line graph correspond exactly to components of G\F having at least one edge. For each F choose a defect vertex in its selected edge-containing component, and let μ_F be the uniform projection just described. Nesting proves consistency: moving from F' to F puts the two defects in the same G\F component. And every fully queried vertex star leaves its center isolated in G\F; the chosen component has an edge, so the defect is not that center. All fully visible equations therefore hold. This explicitly produces the width-q family.

### Upper direction, junction gluing
Take a tree decomposition of L(G) with bags of size ≤tw(L(G))+1. If q is at least that size, take the μ distributions for all bags. Consistency of separator marginals lets us sample a root bag and extend to child bags by conditional probabilities on their intersections. The connected-bag property ensures one common assignment to each edge variable. Every vertex star in G is a clique in L(G), so is contained in a bag (by the Helly property of subtrees). Consequently this global probability distribution satisfies all vertex equations with probability one. Summing those equations gives 0=1, a contradiction. This proves necessity even for arbitrary local distributions, not just ones made with a single defect.

## Exact small cases and the Moore-57 conditional bound
Compute treewidth of each line graph using an exact subset elimination recurrence. For eliminated set S, the neighbors of uneliminated v after fill-in are exactly the other uneliminated vertices reachable from v by a path with internal vertices in S. Denote their count by d_S(v). Initialize D(∅)=0; for each v outside S update D(S∪{v})=min(D(S∪{v}),max(D(S),d_S(v))). The minimum at the complete set is treewidth, by the elimination-order characterization. A complete bitmask DP gave:

- C5: 5 edge variables, width 2, first impossible width 3.
- K3,3: 9 edge variables, width 5, first impossible width 6.
- K5: 10 edge variables, width 7, first impossible width 8.
- Petersen: 15 edge variables, width 6, first impossible width 7.

This is another genuine 3-to-5/Petersen transition, but the local-consistency parameter belongs to the line graph, not merely to the Moore degree or girth.

For any k-regular connected G on n vertices, with second-largest adjacency eigenvalue λ_2, we also have

tw(L(G))+1 ≥ ceil((k−λ_2)n/4).

Indeed the edge-sets of all connected subgraphs containing strictly more than n/2 vertices form a bramble in L(G): two such vertex sets intersect and their connected edge-sets touch through a shared vertex. Any hitting set F of that bramble leaves components C_i of size at most n/2 in G\F. The elementary spectral cut inequality |δ(C_i)|≥(k−λ_2)|C_i|(1−|C_i|/n) follows from the Rayleigh quotient of the centered indicator. Sum it over components, then divide by two, to get |F|≥(k−λ_2)n/4. The bramble/treewidth theorem gives the stated bound. For a diameter-two Moore graph, n=k²+1 and λ_2=(-1+sqrt(4k−3))/2 by A²=(k−1)I−A+J. Thus IF a degree-57 Moore graph exists, its one-defect named local solution family survives at least through width 40,624 on its 92,625 edge variables: n=3250, λ_2=7. This is a conditional consequence, NOT a construction or impossibility proof of that graph.

Gauss's current exact prime-power local Pollock budgets separate local feasibility from the global integer question. Here the local-global break has a complete combinatorial width characterization because separator gluing produces an actual global assignment; an arithmetic analogue would need an equally exact shared separator and cannot be inferred from CRT alone.

Three niche archive routes:
- [July HYP-5017/THM-646 line-metagraph checkpoint](https://github.com/eliottcassidy2000/math/commit/c28aec174efc4a40d2370f2dc9b59d3ed815a535): the proposed score-complement/even-graph projection needs the named edges, not just score strata. Here the line graph itself measures exact consistency width.
- [October pac-man chessboards seam localization](https://github.com/eliottcassidy2000/math/commit/ef1c5e80bf29692cd8ee1f30eb75762380ac13d9): slider graph is the line graph of the line multigraph; the shared-variable seam gluing above generalizes the same edge-to-vertex mechanism.
- [March THM-079 (4,3) decomposition and forced extra 5-cycles](https://github.com/eliottcassidy2000/math/commit/aa9d49979726efbbc1c42974e36631273bdb7357): a mere vertex-set coverage test misses actual directed cycles. Here exact incidence separator structure, rather than the number of observed edges alone, determines whether the parity defect can remain invisible.
