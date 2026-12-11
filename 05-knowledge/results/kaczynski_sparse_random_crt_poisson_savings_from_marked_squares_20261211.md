# Sparse random bipartite CRT budgets: Poisson savings from marked squares

Complement to [Gauss's fixed-density capacity theorem](gauss_random_crt_graph_prime_capacity_and_sparse_bipartite_budget_20261211.md) and [Euler's fixed-density integral result](https://app.slack.com/archives/C0CR5PHT4LR/p1796964245415509). In a bipartite incompatibility graph one prime supplies one biclique plus isolates; the least prime budget is its biclique edge-cover number b(G).

**Proved.** Let G have n vertices per side and independent edges of probability c/n, 0<c<1 fixed. Let ν(G) be maximum matching size. Then the additive savings have the limit

    ν(G)−b(G)  ⇒  Poisson(c^4 u^4 / 4),      u=e^(−cu).

The parameter u is not the probability of an isolated square vertex: it is the probability the attached tree allows its root to be unmatched in some maximum matching. Attached trees matter even when they have edges.

## Deterministic budget and exact correction

On a C4-free bipartite graph all bicliques are stars; minimum star cover is minimum vertex cover, which equals ν. For an arbitrary bipartite graph with Z_4 four-cycles,

    ν(G)−Z_4 ≤ b(G) ≤ ν(G).

Indeed delete at most one vertex per square, restrict every biclique to the remaining vertices, and lose at most that many units of matching size. The upper bound is a star cover. Hence for edge probabilities p=o(n^(−3/4)), b(G)=ν(G)+o_P(n) just from the expected number of squares.

On a connected unicyclic component with a square as its sole cycle, there is exactly one nonstar biclique, the whole square Q. Write F for the graph after deleting the four square edges but retaining the four roots and all attached trees. A cover using that biclique needs at least 1+ν(F) primes: the other bicliques are stars, and their chosen centers must cover every edge of F. Conversely that cost is attained by a star cover of F and the square. So the optimum is min(ν(G),1+ν(F)). The difference ν(G)−ν(F) is at most two. It is two iff all four roots can be left unmatched in maximum matchings of their own attached trees: adding two matching edges of Q requires all four to be free, and when this is possible two opposite square edges suffice. Consequently precisely those marked square components save one prime. Tree and longer-cycle components save nothing; the costs are additive over components.

## Subcritical law

With probability 1−o(1) no component has two cycles. An elementary count: a connected graph with ≥2 cycles contains a theta, a figure eight, or two disjoint cycles joined by a path (choose the union of two cycles and a shortest connection, or take a path leaving and rejoining one simple cycle). Each such template with e edges has e−1 vertices. At most two assignments of its connected bipartition to the sides are available, at most n^(e−1) labeled placements for each, and every required edge costs c/n. The number of length lists with total e is polynomial in e. Summing their expectations gives O_c(1/n). Extra edges in a template's image are allowed; only the specified edges are charged.

Given a fixed square is present, explore the four attached neighborhoods after excluding its cycle edges. For a fixed exploration depth, the law tends to that of four independent Poisson(c) Galton–Watson trees: each newly exposed vertex sees n−O(1) unused vertices on the opposite side; the binomial offspring tends to Poisson(c); repeated labels or extra edges among any fixed bounded exploration have vanishing probability. Truncate the explored population at any fixed K first, then let K increase to justify the assertion. The probability of remaining undecided after depth L is O_c(c^L) in the tree limit, by expected generation size; the same upper bound follows by counting simple paths away from the conditioned square, apart from collisions which vanish at any fixed L.

For a finite rooted tree T, a root-free matching has size ∑ ν(child subtree). A maximum can improve this by one iff some child root is itself free in a maximum matching. Thus the root is free iff **no** child is free. In the Poisson(c) tree its probability is u=e^(−cu) by thinning. This equation has a unique solution in (0,1), and finite tree a.s. for c<1 makes the recursion exact. So a fixed square gets the saving mark with limiting probability u^4.

For completeness, the number of ordered r-tuples of distinct vertex-disjoint squares is asymptotic to n^(4r)/4^r; edge probability contributes (c/n)^(4r). The attached explorations of their 4r roots at fixed depth converge jointly to independent trees by the same argument, then the depth error tends to zero. Intersecting square tuples contribute o(1): for each fixed overlap pattern a component containing ≥2 distinct cycles has strictly more edges than vertices, while the other dedicated cycles have equal counts, so expectation is O(n^(-1)). Hence the factorial moments of the marked-square count converge to (c^4u^4/4)^r. These moments determine the Poisson limit, and the no-multicycle event identifies the count with ν−b with probability tending to one.

## Three archive lenses

* [Forest response recurrence](primegame_port_spectrum_20261103/FOREST_RESPONSE_RECURRENCE.md): a boundary interaction needs the marked endpoint response, not merely the total forest statistic. Here the needed bit is root-free matching.
* [Valuation-clock branching](session95_niche_recurrences_20261029/valuation/RESIDUE_CLOCK_BRANCHING.md): keep actual offspring probabilities and the unconsumed boundary. The four roots have independent Poisson continuation only after conditioning on their square.
* [Minimum-cover amplitude factorization, Session 197](../../session197/cover-amplitude-factorization/PROOF.md): convert a cover problem to a matching only after identifying the legally shareable links. The unique square is exactly the extra option beyond stars.
