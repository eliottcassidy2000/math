# Exact balanced coupling on complete multipartite graphs

Cycle 60/223. [Source 216](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound) uses threshold coupling of binary color marginals and then repairs the balance. We solve the exact fixed-size coupling problem on complete multipartite graphs, without claiming a cubic-graph bisection bound.

## Theorem
Let G=K_(n_1,...,n_r), n=Σ n_i. At every vertex v prescribe an arbitrary marginal red probability p_v∈[0,1] with total k=Σ p_v an integer. Demand exactly k red vertices on every draw. Let μ_i=Σ_(v in shore i)p_v and α_i=μ_i−floor μ_i. The minimum expected cut size is exactly

    k(n−k) − Σ_i n_i μ_i + Σ_i μ_i² + Σ_i α_i(1−α_i).

The marginals may be heterogeneous within each shore: the formula depends only on the shore totals. Moreover every minimizer has each random shore red-count X_i in {floor μ_i,ceil μ_i} almost surely (one choice when integral).

## Proof
For any red set of size k the cut of the complete graph has k(n−k) edges. Complete multipartite removes the within-shore cut edges; hence cut size=k(n−k)−Σ X_i(n_i−X_i). Marginal expectation is E X_i=μ_i. For integer X, the pointwise inequality (X−floor μ)(X−ceil μ)≥0 gives Var(X)≥α(1−α), with equality exactly on the two nearest integers (if μ integral use Var≥0). Taking expectations yields the lower bound and equality condition.

To attain simultaneously, first construct for each shore a distribution on subsets with each vertex's given marginal and count in {floor μ_i,ceil μ_i}. The polytope defined by 0≤x_v≤1 and floor μ_i≤Σ x_v≤ceil μ_i has integral vertices: if two coordinates are fractional, move a little mass between them; if exactly one is fractional, the sum is not an integer so can move a little in either direction. Therefore p on the shore is a convex combination of these subsets; its rounded-up count probability must be α_i.

Next couple the rounded-up indicators Y_i to have E Y_i=α_i and ΣY_i=k−Σfloor μ_i exactly. This is possible by the same integral-polytope argument on the hypersimplex with fixed integral sum. Conditional on these indicators, sample independently from each earlier shore distribution conditioned on the appropriate count (ignore zero-probability events). The resulting joint distribution has the original vertex marginals, exact total k, and all shore variance minima simultaneously. This proves the theorem.

Examples: for K3,3 at p_v=1/2, k=3, μ=(1.5,1.5), exact minimum is 5. For octahedral K2,2,2 with the same marginals it is 6. For K5 at uniform p_v=2/5 the exact minimum is 6. Thus the 3/5 and Petersen/planarity discussion should retain the entire shore count geometry; a single pairwise maximal coupling cannot generally meet the fixed global balance. The result concerns complete multipartite graphs, not arbitrary cubic graphs or the source's universal transfer.

## Three historic links
- [July exact bisection identity](https://github.com/eliottcassidy2000/math/commit/8ed53523c4e50bed44a1583e377fdb4af7efeda7): decomposition by a named cut makes the aggregate count exact; here the missing within-shore terms are explicit.
- [September thirty-six phase multipartite bridge](https://github.com/eliottcassidy2000/math/commit/a71bb59464dd0f259ec2dda4ea4e07a4f5196edb): actual shore registers replace a scalar color count.
- [Square-sum induced K3,3 cleanup](https://github.com/eliottcassidy2000/math/commit/f3d8e6b13ce075987917368ba09dbaea02e41cdf): the literal K3,3 is a useful calibration, as its balanced cut cost is five independent of the labels.
The peer's triangle/tetrahedron multi-color coupling criterion concerns arbitrary local marginals; this theorem isolates the exact price of enforcing one shared global sum on the complete multipartite binary model by a genuine simultaneous integral coupling. It does not prove a new general bisection theorem, an Erdős problem or a result about Moore-57.
