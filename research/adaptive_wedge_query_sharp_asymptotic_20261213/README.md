# The adaptive advantage for reading random tournament wedges vanishes at large budgets

This extends [Euler's exact finite-budget recursion](https://github.com/eliottcassidy2000/math/blob/61e9c355e470132c21f19b8d0722fd90bedbf1d7/research/random_tournament_wedge_adaptive_query_budget_20261213.md) and [Hadamard's three-read comparison](https://github.com/eliottcassidy2000/math/blob/aa830a93e4955766dde5690b62de563e54f38fab/research/random_hamilton_prediction_three_adaptive_reads_20261213.md). The small-budget gain is real. At growing budgets it is a lower-order term, not a constant-factor improvement.

Let W = 4C₃ − binom(n,3), where C₃ counts directed triangles in a uniform labeled tournament. Let V(n,k) be the maximum variance of the posterior mean of W over all policies reading at most k distinct arcs. Uniformly for 1 ≤ k ≤ n−1,
$$
   \binom{k}{2}\ \le\ V(n,k)\ \le\ \binom{k}{2}+O(k^{9/5}).
$$
The adaptive/fixed explained-variance ratio tends to one, even when the ambient order grows arbitrarily fast. The upper bound itself works for all feasible k, whether or not a k-edge star fits.

## Information budget

Let d_i(t) be the net outward score from arcs revealed by time t. Conditional on the transcript, each unread sign is still independent and fair. Each wedge containing the newly read arc and one old arc contributes, with the outward sign at the head opposite to its sign at the tail. Accordingly a query (i,j) gives a martingale increment of the posterior mean with squared conditional size (d_i−d_j)². Orthogonality makes the total explained variance the sum of the expected squared gains. Policies can be padded to k reads when permitted. A fixed k-edge star earns expected gain t at step t+1, since its hub is a t-step simple symmetric walk and the next leaf is fresh. This gives the lower bound.

For the upper bound choose an integer threshold h ≥ 1. Let N be the number of vertices that ever hit absolute score h by time k. At each vertex freeze the score permanently the first time it hits that threshold, and put Q_t equal to the sum of the squares of these stopped scores. A query changes the stopped score at each unfrozen endpoint by an independent-of-the-past fair unit sign, with opposite signs at the two endpoints if both are active. Thus the conditional drift of Q_t is the number of unfrozen endpoints, at most 2. After subtracting the drift, the martingale increment has absolute value at most 4h. Hence E[Q_k²] ≤ 8k²+32kh², by orthogonality of the martingale increments and (a+b)² ≤ 2a²+2b². Since Q_k ≥ h²N,
$$
   \mathbb E N^2 \le (8k^2+32kh^2)/h^4.
$$
Every query with both endpoints now at absolute score at least h uses a different edge within those N vertices. Let B count such queries. Then B ≤ binom(N,2), even though N is revealed only retrospectively. This is where the assumption of one read per unordered pair is used.

Now use the unfrozen potential P_t = Σ_i (|d_i(t)|−h)_+². At an endpoint its conditional mean increment is zero for |d_i|<h, at most one otherwise. This continuous-looking truncation is exact on integer scores: at |d_i|=h it is 1/2. Therefore
$$
   \mathbb E P_t \le t+\mathbb E B.
$$
For a query other than the B exceptional two-high queries, its score difference has absolute value at most √P_t+2h. This is also true if both endpoints are below h. Thus the sum of expected squared gains over these ordinary queries is at most
$$
   \binom{k}{2}+ k\,\mathbb EB
          +4hk\sqrt{k+\mathbb EB}+4kh^2.
$$

The actual gains on the exceptional queries need their own estimate. Write M_i = max_{t≤k}|d_i(t)|. Every exceptional edge contributes at most 2(M_i²+M_j²). There are at most 2k/h vertices in the high set, deterministically: each must have consumed at least h incident reads, and there are only 2k incidences. Consequently all those edges together contribute at most (4k/h)Σ_i M_i². By the elementary L² martingale maximum inequality, EΣ_i M_i² ≤ 4EΣ_i d_i(k)² = 8k. For completeness, the inequality follows by stopping |d_i| at height λ, bounding λP(M_i≥λ) by E[|d_i(k)|1_{M_i≥λ}], integrating in λ and applying Cauchy–Schwarz. The last score-square sum has expected drift exactly two per step. Therefore exceptional queries cost at most 32k²/h in expectation.

Take h = ceil(k^(3/10)). Then EB = O(k^(4/5)), the ordinary error is O(k^(9/5)), and the exceptional error is O(k^(17/10)). This proves the claim. The important separation is between **ever entering** the high set, which is charged with stopped energy, and **reading a comparison within** that set, which consumes a distinct edge.

## Transfer to the actual Hamilton path count

Put R=H/(n!/2^(n−1)) and a=2/[n(n−1)]. By the [exact forest Walsh expansion](https://github.com/eliottcassidy2000/math/blob/3bbfd3c9b1efa4e27e3b9f1bd42a619f86d6cab8/research/random_tournament_path_forest_shells_20261213/README.md), R = 1+aW plus terms on disjoint even paths, with at least four edges for every remaining support. Conditional on a transcript of k reads, the surviving supports must be contained in the k revealed edges. A support with s edges has coefficient at most 2^(s/2)/(n)_s, where (n)_s is the falling factorial. Since (n)_s ≥ (n/e)^s and there are at most binom(k,s) possible supports, the conditional residual is bounded uniformly by O((k/n)^4) when k/n→0. This estimate uses the realized queried set but makes no claim it was fixed in advance.

Thus for k→∞ with k=o(n^(2/3)), the residual is o(k/n²) in L², smaller than the L² size of aW under a star. The same theorem and the L² triangle inequality give
$$
   \sup_{\text{adaptive }k\text{ reads}}\operatorname{Var}\!\left(\mathbb E[R\mid\text{transcript}]\right)
      \sim a^2\binom{k}{2}.
$$
A star has exactly that variance for R, because it reveals no admissible forest past a wedge. This conclusion for R is restricted to the stated sparse-read regime; the wedge theorem does not have that restriction.

## Replay

Run replay.js with Node. It checks the exact conditional gains against all two-, three-, four- and five-read Bellman policies (reporting the optima), and checks the truncated-potential drift and deterministic exceptional-query estimate on seeded adaptive walks. The asymptotic statements are analytic, not extrapolations of finite policy curves.
