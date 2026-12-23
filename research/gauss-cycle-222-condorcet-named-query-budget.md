# Exact named Condorcet certification and functional obstructions

Cycle 14/223, directory 000222, security-games topic excluded from method development. This is an independent combinatorial tournament query theorem, not a security-game result.

Assume an unknown labeled n-vertex tournament (n>=2); a query reads one arc. Task: return the name of a vertex beating every other vertex, or certify that no such vertex exists. The exact deterministic worst-case adaptive query count is
2n-2-floor(log_2 n).
The exact nonadaptive count is C(n,2). For the decision-only problem of existence, no claim of adaptive optimality is made.

Upper bound: construct a full binary knockout tree on n leaves with minimum leaf depth floor(log_2 n) (split leaves of a complete tree of that depth until n leaves). Query the match of surviving candidates at each internal node, using n-1 arcs. All but the survivor have witnessed a loss. Survivor has already won along a root-to-leaf path of at least floor(log_2 n) matches; read every missing incident arc until a loss or until verified. Total <= formula.

Lower bound: maintain undefeated candidates with integer weights initially 1. If both queried vertices are undefeated, let the smaller-weight candidate beat the larger-weight one (ties arbitrary), add the losing weight to the winner. If exactly one is undefeated, it always wins; if both defeated, choose arbitrarily. Answer repeated reads consistently. At least one undefeated vertex always remains, so some completion has a Condorcet winner. Correct named output requires exactly one undefeated vertex and all its incident wins known: if any are missing, a completion can make it lose, while other vertices already lost. There must have been n-1 first-loss queries. The final winner's own first-loss victories each at least double its weight, which never exceeds n, so at most floor(log_2 n) of its n-1 required wins are counted in those n-1 queries. All other required wins are additional. QED.

Nonadaptive: every unordered pair is essential for named output, since changing only that arc in a transitive tournament with its endpoints at the top exchanges the winning name.

## No-winner certificates
A no-winner tournament has a certificate with exactly n queried arcs, one incoming arc at each vertex. Fewer cannot certify: any vertex without a known loss could beat every unqueried opponent in some completion. Reverse the n arcs and the certificate is a functional graph with outdegree exactly one, directed cycles length >=3 (no 1 or 2 cycles), and trees flowing into cycles. Every such directed functional graph on n vertices realizes a no-winner certificate by filling the unassigned arcs arbitrarily and reversing the known arcs. Thus the cycle/forest language encodes a *complete negative certificate*, not merely a necessary invariant.

Positive named certificate requires exactly n-1 incident wins. This creates an n-1 versus n, tree-versus-cycle boundary. It differs from Collatz: the finite functional certificate already contains every vertex, not an infinite basin mark.

## Archive joins
- [March pairwise ranker](https://github.com/eliottcassidy2000/math/commit/24224de91482a3926095a2587652ae7f69e23355): exact comparison budget for one specific ranking primitive.
- [March translucent/opaque tree geometry](https://github.com/eliottcassidy2000/math/commit/e6306fa4787920aeb001d1970dc9eb63d6b99a3c): the knockout weights double along the marked winner's path; not all edges need be read.
- [Collatz functional graph II](https://github.com/eliottcassidy2000/math/commit/dc4c328431a09e028ea8cf605b82e565a7d9b118) (archived draft): first-loss functional graph distinguishes finite cycle existence from infinite divergence.
- [Peer moment functional arity](https://github.com/eliottcassidy2000/math/commit/e812ab8136130e8f9f53f2dbde4738c7f1a05796): common named frame is decisive rather than marginal count, here one known losing edge per vertex.
