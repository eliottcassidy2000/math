# Odd-degree singleton recovery, including the conditional degree-57 Moore case

Let e≥1. Suppose G disjoint n-vertex boards are copies of a simple (2e+1)-regular graph, each with an (e+1)-factor F. There is either no marked vertex or one marked vertex over all boards; the true edge word is its star. A query is one distinct physical edge read, with at most e wrong reports total. The exact full-recovery budgets are

    fixed       (2e+1)nG/2,
    feedback    (e+1)nG/2 + e+1.

In particular, if a degree-57 diameter-two Moore graph exists, it has a 29-factor and these budgets on G copies are **92,625G fixed** and **47,125G+29 adaptive** for e=28. This is conditional graph structure, not a proof about existence. It extends the [one-lie perfect-matching case](https://github.com/eliottcassidy2000/math/blob/6f08768cdcab281273a49e0e6a4bd5611f303b9f/research/cubic-singleton-cut-one-lie-matching-deficiency.md) and the [two-lie 5-regular case](https://github.com/eliottcassidy2000/math/blob/52c8bf00abe5aa60795fb47a8e8ceb59fc0ff83b/research/heraclitus_five_regular_single_vertex_two_lie_exact_recovery.md).

## Upper bound: the parity of the positive count controls ambiguity

Read every factor edge. Two nonzero words of different boards have distance 2(e+1) on that opening, so at most one board fits the full report within e disagreements; if there is none, declare clean. Continue on that board allowing up to all e lies locally, which only enlarges its candidates. If t local responses are positive and a of them meet a given v, its mismatch cost is t+e+1−2a. Thus survival requires a≥ceil((t+1)/2). The unused signature of v is its e remaining incident edges.

**One rival.** If clean is also possible (t≤e), it has e−t lies left, versus 2a−t−1 for v. Probe any

    (e−t)+(2a−t−1)+1 = e−2(t−a)

distinct unused incident edges. This number is positive when both hypotheses survive and at most e. The two restricted radius balls cannot intersect. If clean is already excluded, no probes are needed.

**Several rivals.** For even t=2k, two vertices each meeting ≥k+1 positives use at least 2k+1 distinct positive edges since two stars overlap in at most one edge; impossible. For odd t=2k+1, any two candidates must each meet exactly k+1 positives and share their connecting positive edge. Hence both have spent all their lies, and their unused signatures are disjoint. Three candidates would cover at least 3(k+1)−3=3k positive edges. This is impossible for k≥2; for t=1 there are only two endpoints; for t=3 the only three-candidate case is a positive triangle. Thus the only branching cases have at most two rivals, or three at t=3. If clean has been excluded, test at most k_r−1 edges for k_r rivals because their residual supports are disjoint and truthful. If clean has e−t lies left, check one residual edge per rival until the first positive (or the last rival is reached). Choose only that rival thereafter; a rival needs e−t+1 positives from its unused star to beat clean. Worst price k_r−1+(e−t+1) is at most e+1 for two rivals (t≥1), and at most e for the three-rival case (t=3). This procedure never requires rereading a physical coordinate.

## Lower bounds

Any fixed bank must meet each vertex star at least 2e+1 times, hence must read all edges. On all edges distinct adjacent stars are at distance 4e and nonadjacent stars at distance 4e+2, so full recovery is possible as well as detection.

Let Q=(e+1)nG/2. On the all-zero transcript of any optimal feedback policy, stop at the first valid leaf; every vertex must have queried degree at least e+1, so at least Q reads. If the all-zero path has Q+1 or more, but fewer than Q+e+1 reads, flip its last response to one. By minimal stopping, some star contains that edge and has exactly e+1 queried positions, so this rival has spent precisely e lies and clean a single lie. The next e−1 replies can all follow that star and still be mimicked under clean, forcing at least e extra reads. If the all-zero path has exactly Q reads, all queried degrees are e+1. Flipping its last reply leaves both endpoint stars viable, with disjoint unused e-edge supports and no lies left; clean has e−1. Answer zero at the first extra query, retaining one whole residual star. Its next e−1 answers can still be mimicked by clean, giving a lower bound of e+1 extra reads. This argument already bounds detection, so it also bounds full recovery.

## Why the 29-factor follows from Moore's parameters

The [degree-57 Moore adjacency identity](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/05-knowledge/results/moore_57_mixed_alignment_spectral_20261127/README.md) gives n=3250 and A²+A=56I+J, so the only nonprincipal eigenvalues are 7 and −8. The Laplacian gap 50 gives |∂S|≥50s(1−s/3250) for s=|S|≤1625 by subtracting the constant component of the indicator. For s≥2 this exceeds 57; singleton cuts have size 57. Thus the edge connectivity is 57.

For every deleted vertex set U, each odd component of the remainder sends at least 57 edges to U. (At U=∅ the connected graph has even order.) The total going into U is at most 57|U|. So there are at most |U| odd components, and Tutte's one-factor theorem gives a perfect matching M. After deleting M the 56-regular graph decomposes into 28 spanning two-factors: orient each Euler circuit and split each vertex into its incoming and outgoing copies, obtaining a 28-regular bipartite graph whose perfect matchings, peeled successively, give the two-factors. Take M and any fourteen such factors. This proves the required 29-factor, not that all factors have the connectivity needed for arbitrary-cut recovery.

The same spectral calculation gives a non-singleton-cut barrier for the full graph, but the recovery decoder used here is only for a single marked star. No inference about a literal signed Collatz scale is made.
