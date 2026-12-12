# Sparse rewiring cannot cover the Chan–Pak spectrum

[The finite run-color transfer for s reversed edges](https://github.com/eliottcassidy2000/abstract-structures/commit/6dda15ba2bda9601eb263bf268759c20e43011d7) makes the fixed-s stratum explicit. Its image is in fact sparse even when the tournament order is allowed to vary without bound.

Let H(T) count directed Hamiltonian paths of a tournament T. Say T has budget s if, for some order of its vertices, at most s arcs go backward. Let V_s(X) be the set of H(T)≤X taken over all budgets at most s and all orders. For fixed s≥1,
    |V_s(X)| = O_s((1+log X)^(2s−1)).
Consequently no fixed-rewiring construction can give every sufficiently large odd count. More quantitatively, for every ε>0, budgets at most (1/3−ε) log X/log log X cover o(X) values up to X. The minimum backward budget that would suffice for a positive fraction of odd integers up to X is at least (1/3−o(1)) log X/log log X. This does not assume the full Chan–Pak conjecture, and does not show that larger budgets suffice.

**Active gap lemma.** In a fixed presentation mark every endpoint of a backward arc. Remove all unmarked vertices outside the interiors of every backward-arc interval. Each such vertex v is an ordinal singleton: all earlier vertices point to v, v points to all later vertices, and the absence of any backward edge spanning v means all earlier vertices point to all later ones. Thus all Hamiltonian paths pass sequentially through the earlier part, v, and the later part. Inserting or deleting v is a bijection. Removing all such vertices keeps H(T), the order of the marked vertices, and every backward edge.

Now take an interior gap between consecutive marks, with g≥1 remaining unmarked vertices. It is inside the interval of a particular backward edge (there is no marked endpoint internal to this gap). Each odd-size subset of its unmarked vertices, inserted in increasing order between that edge's earlier and later endpoints, forms a directed odd cycle once that edge closes the path. All other edges among those chosen vertices are forward because an unmarked vertex is not an endpoint of a backward edge. There are 2^(g−1) such cycles. The positive tournament expansion of [Grinberg–Stanley's Rédei–Berge symmetric function](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf), specializing to the Hamilton count, includes the empty odd-cycle packing with weight one and each such singleton cycle packing with weight two. Therefore
    H(T) ≥ 1 + 2^g.
This works regardless of overlapping backward intervals or interactions between marked arcs. In particular every active gap when H(T)≤X has length at most floor(log_2(X−1)).

**Counting the compressed presentations.** If there are r≥1 backward arcs, their ordered marked endpoints number t≤2r. Choose their positions in the compressed order, specify the r backward pairs among the t marks, and specify the t−1 gap lengths. This determines the entire compressed tournament. Let L=1+floor(log_2(X−1)) for X≥2. There are at most
    1 + Σ_(r=1)^s Σ_(t=2)^(2r) binom(binomial(t,2),r) L^(t−1)
possible values, where the initial one accounts for the transitive tournament. This proves the fixed-s bound without further regularity assumptions or relying on cancellation in a generating function.

For variable s≥1 the expression is at most 1+2s²(2es)^s L^(2s), since binom(binomial(t,2),r)≤(2er)^r. For s≤(1/3−ε) log X/log log X its logarithm is at most (1−3ε+o(1))log X, giving the asserted density obstruction. The constant 1/3 is a bound from endpoint-descriptions and active gaps, not a claimed optimal threshold.

This shows why simply lengthening the gaps of a fixed collection of backward joints cannot solve the global odd-count problem. A construction must both grow the number of genuine joints and control the resulting arithmetic of the count.
