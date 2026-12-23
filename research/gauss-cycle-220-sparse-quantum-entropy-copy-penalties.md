# Sparse entropy-copy penalties on cubic graphs

Cycle 12/223, source 000220 [the unrestricted quantum Zhang–Yeung inequality](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/tex/inequality.tex). The source's proof establishes ZY+10^5 epsilon >=0, where epsilon is the maximum of all ordered within-label conditional entropies. We reduce the number of terms required in the penalty, not the number of systems.

For a graph G on disjoint quantum systems put c_ij=S(i|j), R_i=sum_{j~i}c_ij and P(G)=sum_i R_i. Every row with degree >=2 is nonnegative, by weak monotonicity (WM), which gives c_ij+c_ik>=0 for distinct j,k. Every row of degree >=3 has R_i>=each named c_ij, since the remaining terms sum nonnegatively (an even pairing or averaging all pair sums). If degree >=4 then R_i>=any sum of two different entries by the same reasoning.

## Sparse propagation
For four distinct systems i,b,j,d,
c_ij <= c_ib+c_bj+c_bd.
Indeed S(i|j)=S(ib|j)-S(b|ij) <= S(i|b)+S(b|j)+S(b|d), by SSA, then WM on b with conditioning systems ij and d.

In any connected simple graph of minimum degree 3, pick a shortest path from i to j. For each intermediate vertex b choose a third neighbor d distinct from its predecessor and successor. Such d is not j unless j is the successor (which was excluded), by shortestness. Repeatedly apply the four-system inequality, charging each internal vertex two distinct outgoing edges and the initial vertex one. No vertex is visited twice. Each charge is <=2R_b, and R_i>=0, so max_{i!=j} c_ij <=2P(G). If minimum degree >=4, the same proof with the sharper pair bound gives max c_ij <=P(G). This proves dimension-free sparse control.

Minimum degree 2 alone does not suffice: give each edge of a cycle C_n (n>=4) an independent EPR pair, with each vertex holding its two incident qubits. Neighbor conditionals are zero; nonneighbor conditionals equal 2. Thus P(C_n)=0 although epsilon=2. The third port genuinely matters, not just graph connectivity.

## Consequences for the source
Use a K_3,3 on each six-system label and a cube graph on each eight-system label. Then 42 undirected edges, or 84 directed conditional entropies, suffice rather than 86 undirected edges / 172 directed terms. Define P as sum of the four penalties. The source's proved epsilon inequality immediately gives ZY+2*10^5 P >=0.

For an unchanged coefficient 10^5, use two joined hubs, each adjacent to every leaf, and a perfect matching of the even number of leaves. Each leaf has degree 3; each hub degree n-1>=5. Every unobserved pair has a two-step path through a hub. The initial single term is bounded by its row and the hub's two terms by its row, so epsilon<=P. This uses 11 edges for six systems and 16 for eight, hence 54 undirected /108 directed terms overall.

The same Vámos witness in the source has every c_ij within a label equal to zero, and ZY=-1; sparse penalties still separate it from the entropy cone despite it satisfying basic inequalities. This is a paper-level corollary of the source's epsilon-bound, not an independent reproof of the approximate copy lemma or a new four-system result. No Lean rerun.

## Archive joins
- [March tournament tiling hypercube funnel](https://github.com/eliottcassidy2000/math/commit/11c1e532aa08a2af2b402c5028c65aff14a66364): the cube's three named directions are exactly enough for a spare comparison port on every route.
- [Paired-prime marginal entropy gluing](https://github.com/eliottcassidy2000/math/commit/0aef904ac8010b6102965546d8da650a33f0389d): marginal coordination must be priced, not assumed; here the missing edges are controlled explicitly by the oriented conditional entropy budget.
- [89 clock/Petersen cubic corner](https://github.com/eliottcassidy2000/math/commit/162196874e098114ea0aa3d70aaa988e384f3584): Petersen is also a valid cubic comparison graph, with 15 rather than 45 unordered reads for ten spares. No implication about Moore 57.
- [Peer profinite weak descent](https://github.com/eliottcassidy2000/math/commit/379d13054856c5cbce5227f13bd965dbb488998f): finite weak monotonicity may erase information; here a two-degree graph explicitly erases the nonneighbor discrepancy, and a distinct third port restores the needed control.
