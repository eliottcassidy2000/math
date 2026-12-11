# The near-complete CRT budget: Sperner codes plus small complement components

This complements [Euler's denser logarithmic lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796964730969879). Let G be the bipartite incompatibility graph with n vertices per side and edge probability 1−q. Its prime budget b(G) is the biclique-cover number. Here the **missing** graph F has probability q.

**Proved.** Put m=q n². If m→∞ and qn≤c0<1, then with high probability

    log_2 m + (1/2)log_2 log_2 m − O_(c0)(1)
      ≤ b(G) ≤ log_2 m + O_(c0)(log log m).

In particular b(G)~log_2 n for q=c/n with 0<c<1. If qn→c∈(0,∞), also allowing c≥1, one still has b(G)=Θ_c(log n) with high probability. In the much sparser missing regime q² n³→0 there is an exact random answer: if Z is the number of missing entries, with high probability b(G)=κ(Z) for Z≥2, where κ(m)=min{k: binom(k,floor(k/2))≥m}; at Z=0,1 the values are respectively 1,2 for n≥2. Thus qn²→ξ finite gives this explicit image of Poisson(ξ).

## Crown lower bound, and exact code when the complement is a matching

Take any m isolated edges in F. The induced nontarget-zero pattern on their endpoints is the crown: G has all off-diagonal incidences and no diagonal. In a k-biclique cover let S_i be the set of rectangles containing row i. If i≠j, the (i,j) entry requires S_i not contained in S_j (a rectangle using column j cannot use row j). So the S_i form an antichain, of size at most binom(k,floor(k/2)) by the random-maximal-chain proof of Sperner. Conversely assign any m distinct middle-layer codes. For each bit use the rectangle of rows containing the bit and columns whose code lacks it. This covers precisely all off-diagonal ordered pairs in the crown. Universal rows in G use every bit and universal columns receive every bit, without spoiling the cover if codes are nonempty and proper, which holds for m≥2 under the minimal κ(m). This proves the exact matching case. The special Z=1 cannot be a single rectangle when both a universal row and a universal column exist, and two stars-of-banks suffice.

In the random model, the number J of isolated F-edges has mean m(1−q)^(2n−2) and concentrates relatively whenever m→∞ and qn=O(1). For a disjoint pair of edges the joint isolation probability is the product times (1−q)^(-2), while pairs sharing endpoints have negative covariance. Thus Var(J)≤EJ+O(q(EJ)²); relative concentration follows. Hence J is a constant fraction of m with high probability, and Stirling gives the stated refined lower bound. If q²n³→0, intersecting edge pairs in F have expectation O(q²n³), so F is literally a matching with high probability.

## Cover between components once, then parallelize the inside

For every F-component with at least one edge, assign one common middle-layer code to all its vertices (the row and column use the complementary test at the bit). With κ(number of these components) rectangles, cover every G-entry between distinct such components and no entry inside. Universal rows or columns can be handled with two extra rectangles. Cover the G-entries **inside** each component by a separate local construction; then merge rectangle number j over all components, padding shorter lists with empty rectangles. Such merging creates only legal cross-component entries, already allowed. The overhead is the largest local cover, not their sum.

If an F-component is a tree of size s, its local G-cover costs O(log(s+1)): remove a centroid, and cover all its legal entries to the current other side by one rectangle. The remaining components each have size at most s/2. Partition them into at most two groups of size at most 2s/3 rounded up: if a component already has size at least s/3, take it alone, otherwise accumulate components to at least s/3 but less than 2s/3, or take all if their total is smaller. Cover cross-group entries in both directions with two rectangles. Recurse on the groups, which are now forests; for a disconnected forest choose a centroid only in a component larger than half the current group, otherwise skip that step and partition directly. At each depth the distinct active groups have no F-edge between them, so rectangle lists can again be merged, costing at most three rectangles per depth. Terminate groups of bounded size by a constant-size cover. A unicyclic component reduces to a forest by removing one point on its cycle, at cost one extra rectangle.

For qn≤c0<1, with probability 1−o(1) every F-component is a tree or unicyclic: the subcritical theta/dumbbell/figure-eight count from the [marked-square note](kaczynski_sparse_random_crt_poisson_savings_from_marked_squares_20261211.md) applies to F. Moreover the largest component containing an edge has O_(c0)(log m) vertices. Condition on any proposed edge being present, and dominate its exploration by two-root branching with independent Bin(n,q) offspring (the actual number of unused labels is at most n). There is a fixed small positive θ such that E exp(θ(B−1))<1 uniformly for qn≤c0. If two-root exploration survives s steps then its offspring sum minus s is at least −2, giving an exponentially small upper bound by the mgf. Sum over proposed edges with the edge probability included, paying m, and choose the size bound a sufficiently large multiple of log m. Finally the number of nontrivial components is at most the number of F-edges, which is O(m) with high probability by binomial concentration. Stirling and the merged local overhead give the claimed upper bound.

## General fixed mean: bounded degeneracy suffices for order log n

When qn→c finite, F has bounded degeneracy w.h.p. For a sufficiently large fixed integer d, union-bound vertex sets of size s with ≥ds/2 edges. Using binomial bounds, the expected count is at most

    [ (2en/s) (e C s/(d n))^(d/2) ]^s

for a fixed C bounding qn, with impossible s omitted and integer rounding harmless by bounding (e C s/(dn))<1. Choose d so the bracket is at most (1/2)(s/(2n))^(d/2−1); summing separately below and above √n gives o(1). Any subgraph of minimum degree ≥d would give such a set. Thus orient F with outdegree ≤d by repeatedly removing a low-degree vertex.

Sample each row and column with probability ε=1/(d+1), independently. Retain a sampled vertex only if no sampled vertex is an out-neighbor in F. The surviving sets form a legal G-biclique. For a given G-edge its two endpoint selections and all their at most 2d forbidden out-neighbor selections are independent except harmless repetitions; this edge therefore survives with probability at least ε²(1−ε)^(2d)>0. Repeat O_d(log n) times and union-bound over G-edges. Together with the crown lower bound this proves the claimed order even above the missing-graph giant transition.

## Fresh archive draws

* [Charge-complete separator sections](guarded_component_completion_20261024/theory/SEPARATOR_SECTIONS.md): separate the actual shared boundary before reusing local slots. Here separator deletion is what makes parallel rectangle unions legal.
* [Hypercube fixed-residue detector](absolute_shtuka_hypercube_optimal_fixed_detector_20261210.md): require both directed distinctions simultaneously; inclusion-free middle-layer codes are exactly the budget for a missing matching.
* [Trees on five vertices and converse quotients](trees5_tournaments4_erdos_sos_20261005.md): separate trees from their one-cycle completion; one cut point reduces the latter to the same recursive cover.
