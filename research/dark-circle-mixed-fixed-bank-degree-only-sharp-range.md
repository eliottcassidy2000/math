# Dense mixed-fault banks: when degree alone certifies every optimum

Use [Hardy's exact mixed-fault budget and cut criterion](https://github.com/eliottcassidy2000/math/blob/933d205e58f0295dca0db99152a974b10887ed1e/research/hardy-dark-circle-fixed-mixed-errors-erasures-sharp.md). Write D=2t+e+2 for the required minimum degree of the fixed extra-comparison graph G on m labels. One arbitrary label may be the antipode and become irrelevant. Thus G must have edge connectivity at least D−1 after deleting any one vertex.

**Degree-only classification.** For D+1≤m≤2D, every graph of minimum degree at least D works. In particular every D-regular graph works when mD is even, and every graph with one vertex of degree D+1 and all others of degree D works when mD is odd. These are exactly all optimal banks in this range.

After deleting v there are N=m−1≤2D−1 remaining vertices of minimum degree δ≥D−1. On the smaller shore of any cut of size a, 1≤a≤floor(N/2)≤D−1, the cut has at least a(D−a)≥D−1 edges. This proves sufficiency without requiring high vertex connectivity. Conversely deleting a neighbor of a vertex of degree <D fails the cut isolating that vertex, and minimizing the number of edges forces precisely the stated degree sequences.

**First size outside that range.** At m=2D+1 the only extra checks needed after the minimum-degree test are balanced D-versus-D cuts after deleting one label. Indeed the same small-shore argument excludes every other failure. This is genuinely necessary for all D≥3, even at the optimal edge count:
- Take two disjoint D-cliques A and B, and a possible antipode v.
- For even D, join the cliques with a matching of D/2 edges and attach v to every vertex unmatched by that matching. The bank is D-regular.
- For odd D, use a matching of (D−1)/2 edges and again attach v to every unmatched vertex. Only v has degree D+1; all others have exactly D.

After deleting v the A|B cut has only floor(D/2) edges, at most D−2 for D≥3, so these optimum-size degree sequences are no longer sufficient. This is a named balanced-grid fault, not a claim that no optimum exists; Hardy's construction supplies good banks there. In the clean case D=2 this counterexample does not apply at m=5.
