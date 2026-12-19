# Erdős #600: simultaneous clones without deleting any old edges

The [degree–book ledger](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-1033-600-linear-degree-book-ledger.md) compares the degree sum of a triangle and the maximum book above Mantel. At the fixed caps of [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), the archive's [marked-triangle clone](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_erdos1033_600_triangle_cloning_tail_gap_20261212.md) turns a different triangle degree sum into an actual edge gain. The [fractional batch clone](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md) repairs collisions by deleting blocks. Here a circular arrangement avoids the collisions to begin with.

## The conflict graph and a balanced batch

Let G have n vertices, m edges, and between 1 and b triangle pages on each edge. Put an edge xy in the conflict graph C when x and y are two distinct pages of some same old edge. A set of vertices independent in C may be doubled all at once, making independent twins and replacing every old edge by the entire cross block. The page count of each edge copy is its old count plus the number of selected old pages, hence between 1 and b+1. With clone set S the exact edge gain is

    sum_{v in S} d_G(v) + e_G(S).

The second term counts edges between the two new twins whenever their originals were adjacent. This directly extends the marked-triangle score: in that case the second term is three and the obstruction is a pair of corners occurring as pages together.

**Circular spacing lemma.** If a graph C on n sites has maximum degree D and
`4(k−1)D + 2k−1 < n`, then one can put its sites around a circle so that every k consecutive sites are independent. Choose a circular permutation minimizing the number of C-edges with endpoints at cyclic distance less than k. For a short edge take one endpoint v, at position i. To swap v with the vertex w at position j, forbid:
1. the at most 2k−1 positions at distance less than k from i;
2. the at most 2(k−1)D positions at positive distance less than k from the position of any neighbor of v;
3. the at most 2(k−1)D positions occupied by any neighbor of a vertex at positive distance less than k from i.

A permissible swap introduces no short edge incident to v or w and removes the chosen one, contradicting minimality. A uniform k-window in the resulting order has inclusion probability exactly k/n at every vertex. Thus one window has degree sum at least 2km/n, regardless of how degrees and conflicts correlate.

## A graph-independent range of batch sizes

Write d̄=2m/n and c=b(b−1)/2. The number of old edges for which v is a page is the number of triangles through v, at most b d_G(v)/2. Each contributes at most b−1 conflicts incident to v. Thus D≤c·max d_G.

For any k≤n with `4(k−1)c k d̄ + 2k−1 < n`, there is a triangle-supported graph on n+k vertices of cap at most b+1 with at least m+ceil(2km/n) edges, and it contains G unchanged. If max d_G≥k d̄, clone just a maximum-degree vertex and add k−1 isolated sites. Otherwise the circular spacing lemma applies and one k-window supplies the gain. For b=1 there are no conflicts, so every k≤n works directly without isolated sites. For b≥2, one sufficient range is k≤n/4 and `8c k² d̄≤n`. In particular the guaranteed batch capacity at fixed b grows as the density tends to zero. When the measured conflict degree is small the graph-specific lemma may permit much larger batches.

## What this gives the extremal problem

Write F_b(n) for the extremal edge count under cap b and g_b(n)=F_(b+1)(n)−F_b(n). Whenever the batch bound applies at n, it gives the exact stride inequality

    F_(b+1)(n+k)/[(n+k)(n+2k)] >= F_b(n)/[n(n+k)].

For a fixed stride k, the small-density theorem for fixed books makes the condition eventually hold. Telescoping on each such progression from N, and using the same density limit at its far end, gives

    sum_{j>=1} g_b(N+jk)/[(N+jk)(N+(j+1)k)] >= F_b(N)/[N(N+k)].

The normalization records an exact finite-step gain, not an asymptotic approximation or permission to use a varying stride inside this telescope. It neither proves divergence of the gap at every n nor resolves the adjacent threshold ratio. The same-order bottleneck is untouched: one still needs to pay for the k new sites without losing the gain.
