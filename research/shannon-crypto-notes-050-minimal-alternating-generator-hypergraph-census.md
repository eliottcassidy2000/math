# Minimum triple-support generating families for alternating groups

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000050-key-agreement-from-composable-keys/README.md. Transfer only support geometry of ordinary 3-cycles in finite permutation groups. We do not study or implement a cipher or attack.

A family of distinct 3-element supports on n named vertices generates A_n via any choice of one cyclic orientation on each support if and only if its incidence hypergraph is connected. Necessity: generated permutations preserve each connected component. Sufficiency: start one triple and add triples meeting the accumulated vertex set along a connected ordering. If a new triple meets at two vertices, conjugates by the existing A_S give all unordered pairs in S (A_S is transitive on pairs for |S|>=3), with inverses supplying either orientation, hence A_{S+1}. If it meets in one vertex, conjugate an old 3-cycle containing that vertex by the incoming cycle, producing a triple on two old vertices and one new. First add this new vertex, then use the original triple to add the other. An internal triple adds no vertex. Induction proves the assertion.

Connectivity requires at least ceil((n-1)/2) supports, since every new triple adds at most two vertices; this is achievable by a loose tree for odd n and by one shared pair followed by loose extensions for even n. For the minimum number of supports, the labeled support census is:
    n=2m+1:  (n-1)! n^(m-1)/(m! 2^m)
    n=2m >=4: (2m-1)! sum_{j=0}^{m-2} m^j/j!
For oriented generators multiply by 2^m. The odd incidence bipartite graph has n+m nodes and 3m edges, hence is a tree; the even case has equal node/edge count, hence precisely one cycle.

Proof of census. Rooted loose 3-hypertrees have exponential vertex generating function T=x exp(y T²/2), with y marking hyperedges. The unordered pair of branches belonging to each hyperedge accounts for /2, and the set of such pairs for exp. For odd n divide rooted count by n. Lagrange inversion gives [x^n y^m]T= n^(m-1)/(m!2^m), proving first expression after multiplication by n!/n.

For the even case the unique cycle of the bipartite incidence graph has l>=2 hyperedges and l vertex nodes (length 2l). Each cycle hyperedge has one remaining branch rooted at a vertex; each cycle vertex has its own attached loose-tree branches. Thus its EGF is (y T²)^l/(2l), accounting for rotation and reflection, including l=2 (two cycle vertices and two distinct incident hyperedges with different third vertices). Unicyclic simple hypergraphs are exactly these decorated cycles, with disjoint vertex labels across rooted trees. No repetition of a triple is permitted or introduced. Lagrange inversion yields
    [x^(2m) y^(m-l)]T^(2l) = (l/m) m^(m-l)/(m-l)!,
then multiply by y^l/(2l), sum l=2,...,m and multiply by (2m)!. This is the claimed even law.

Exhaustive supports through n=8 (test all minimum-size subsets of triples, propagate reachability from vertex0): 1,6,15,480,735,65520 for n=3,...,8. The odd/even distinction is genuinely topological: tree versus one cycle. This is a labeled generating family census, not the number of A_n automorphism towers or distinct tournaments. It is a finite dictionary between the hidden 3+1 structure and group connectivity (the parent register is the root of an incidence tree).

## Archive roots
- [bsd-mixed-triangle-vertex-transitive-cut-suspension.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-mixed-triangle-vertex-transitive-cut-suspension.md): the connected triangle read bank generalizes here from pair moves to generating cycles.
- [bisection-clones-and-triangle-parity-syndromes.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bisection-clones-and-triangle-parity-syndromes.md): higher-order incidence is essential even when balanced pair data agree.
- [alternating-prime-wheel-sharp-gap-square-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/alternating-prime-wheel-sharp-gap-square-budget.md): alternate cycle phase and total budget now have a distinct unicyclic even species.

This complements the peer recursive carousel automorphism decoder by identifying an exact odd/even boundary for generation of the full alternating group rather than automorphism counting of one tournament.
