# The local #1033 read gives an all-cap clone inequality for #600

2026-12-12. [Erdős #1033](https://www.erdosproblems.com/1033) asks for a triangle with large ambient degree sum. [Erdős #600](https://www.erdosproblems.com/600) asks how many edges force a book once every edge is triangle-supported. A route from one local read to the other is to clone a **single** vertex rather than the entire marked triangle. This extends [the cap-one, three-clone subsequence argument](https://github.com/eliottcassidy2000/math/commit/e7e9072ff5ecea4b238fb5ed7afa7bd452820a8d) to every fixed book cap, without assuming any conjectural #1033 estimate.

## The exact local transfer

Let F_r(n) be the maximum number of edges of a graph on n vertices in which all edges have a triangle and no edge has more than r pages. Thus e(n,r+1)=F_r(n)+1. Given such a graph and a vertex v, add a nonadjacent twin v' with exactly v's neighborhood. The gain in edges is d(v). Every new incident edge v'x belongs to a triangle because the old edge vx did. Its page count equals that of vx. An old edge gains one page exactly when both endpoints neighbor v, and gains at most one in any case. Thus the new graph is triangle-supported with book cap r+1.

In particular a large degree-sum triangle T certifies a one-vertex gain of at least one third of its degree sum (choose its largest-degree corner). This uses the #1033 read itself, not just a shared occurrence of triangles. At the sparse extremizer the simpler average-degree guarantee suffices: clone a largest-degree vertex to obtain
```
F_(r+1)(n+1) ≥ (1+2/n) F_r(n).
```
This argument works for every r≥1. It does not claim that cloning several vertices simultaneously raises the cap by only one.

## A weighted consecutive-gap law

For fixed r let G_r(j)=F_(r+1)(j)−F_r(j)=e(j,r+2)−e(j,r+1). Divide the preceding inequality by (n+1)(n+2) and telescope. By the [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17), F_r(n)=o(n²): a graph at cap r has at most r·e(G)/3=O_r(n²) triangles, while eliminating them needs at least e(G)/(3r) edge deletions because every edge was supported. Hence for every n≥1,
```
F_r(n)/(n(n+1)) ≤ sum_(j>n) G_r(j)/(j(j+1)).
```

For the lower scale, the classical tripartite progression construction from a [Behrend set](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/) gives F_1(n)≥n² exp(−C sqrt(log n)) for sufficiently large n and some absolute C. Explicitly take disjoint copies of [N], [2N], [3N] and include three edges for each triangle (x,x+d,x+2d), x∈[N], d in a progression-free subset of [N]. Any triangle recombines three allowed differences satisfying d1+d2=2d3, so all are equal. Every edge is in exactly one triangle. Pad with isolated vertices to pass from 6N to all n.

**Consequence.** For each fixed r≥1 and every C'>C, infinitely many j satisfy
```
e(j,r+2)−e(j,r+1) > j exp(−C' sqrt(log j)).
```
Otherwise the weighted tail is O((sqrt(log n)+1) exp(−C' sqrt(log n))), by integration after substituting u=sqrt(log x), contradicting its lower bound ≥constant·exp(−C sqrt(log n)). In particular the gap exceeds j^(1−ε) infinitely often for every fixed ε>0, at *every* fixed adjacent pair of page thresholds r+1 and r+2. This does not prove eventual divergence or that the consecutive ratio tends to one.

Another direct consequence is that the relative gaps G_r(j)/F_r(j) cannot be summable: the finite telescoping inequality in multiplicative form bounds F_r(n)/(n(n+1)) by the later normalized value times the product of 1+G_r(j)/F_r(j). A finite product would contradict the normalized value tending to zero. A relative gap may still tend to zero without being summable.
