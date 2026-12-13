# Erdős #600: polynomial packs of private-tip grids in the high-codegree region

[Euler's high-codegree matching](https://github.com/eliottcassidy2000/each-problem/commit/c7ab1949ae8570a9ae000bb0689ac4d050d3de1c) locates many pairs with a large common neighborhood. The next structural step is stronger than a pair matching: a complete bipartite rectangle of growing dimensions, with a different old triangle tip on **every** cross edge. This does not give the exterior guards needed for cap-two repair.

Let G have n vertices and exactly one triangle on each edge. Assume its average degree d satisfies d≥n exp(−C√log n) for a constant C. Fix 0<β<1. There is a constant c>0 (depending on C,β) such that, for all sufficiently large n, G has

    n^(1−β−o(1)) pairwise vertex-disjoint marked grids,
    each with shores of sizes t=floor(c√log n), b=floor(n^β),
    and tb distinct tips.

An arbitrary bounded set X can be avoided by all shores **and** all old tips. More generally the same asymptotics hold after initially avoiding up to d/12 vertices. The d hypothesis holds for cap-one extremizers and for one-page hosts at bounded edge gap from the cap-two maximum; it follows from the near-quadratic Ruzsa–Szemerédi lower construction rather than the K₃ tensor lower bound. The restriction to one page means every old edge is covered.

## 1. A one-page graph supplies a private-tip array automatically

In any complete bipartite subgraph A×B with both shore sizes at least two, each shore is independent. An edge within A, for example, would already have two witnesses in B. The unique triangle tip of a cross edge ab is therefore outside both shores. If a vertex outside is adjacent to both shores, let its neighbor sets there be U and V. Every pair in U×V gives a triangle with this vertex. Since every edge from this vertex has just one page, if U,V are nonempty each must have size one. Thus the tb tips are all distinct, and each tip's only neighbors in either shore are its two named endpoints. The subgraph induced on the tips need not be independent.

## 2. Triangle-clean removal and common-neighbor sampling

To exclude X, remove all three edges of every original triangle touching X, and regard the freed vertices as isolates. No remaining edge loses its page because the original triangles partition the edges. The number of removed edges is at most (3/2)∑_(x∈X)d_G(x)≤(3/2)n|X|. Hence up to d/6 excluded vertices still leave average degree at least d/2.

In the cleaned graph, draw t vertices independently with replacement. The expected size of their common neighborhood is

    sum_v (d_clean(v)/n)^t ≥ n (d/(2n))^t

by convexity. Distinctness costs at most binom(t,2) in this expectation: the repeat event has probability at most binom(t,2)/n and the common neighborhood has size at most n. With t=floor(c√log n) and c sufficiently small, the lower bound after subtraction is still larger than n^β. Thus a distinct t-set has at least b common neighbors. The two shores cannot overlap, since the underlying graph has no loops. The private-tip statement applies before and after cleaning because all surviving edges have their original unique page.

Greedily put all t+b+tb vertices of each new grid into the exclusion set. Starting after at most d/12 exclusions, this yields at least floor(d/(12(t+b+tb))) disjoint grids, as claimed.

For the density input at every n, take an odd M comparable to n/3 and a 3AP-free set S⊂[1,floor(M/4)] of size M exp(−O(√log M)), using [the Behrend/Ruzsa–Szemerédi construction](https://assets.cambridge.org/97811076/51951/excerpt/9781107651951_excerpt.pdf#page=6). Use tripartite triangles (x,x+s,x+2s) mod M and pad with isolates. The triangle condition is an arithmetic progression in S; modular and ordinary solutions agree in this range. Since 2 is invertible modulo M, every edge belongs to a unique named triangle. There are 3M|S| edges. Subtracting a bounded amount from this lower bound still gives the assumed density.

## 3. A grid repair in isolation, and the reason it does not transfer automatically

In the isolated grid, with no edges between its tips, fix a derangement σ of A. For every tip w_ij on a_i b_j, add the spoke a_σ(i) w_ij. Every cross edge gains one page because σ is a permutation. Every old B-spoke and every new A-spoke is supported, and no edge has more than two pages. Then pair tips disjointly within each row i, adding one tip-tip edge per pair. Each such edge has exactly the two root witnesses a_i and a_σ(i), and each A-spoke picks up at most one page from the matching. The B-spokes are unchanged. This gives tb+t floor(b/2) insertions, without deleting an edge. It is a constructive lower bound for the isolated model, not an optimality assertion.

For the bounded-gap application, first clear the [low-codegree endpoint cover](https://github.com/eliottcassidy2000/math/commit/6071fd34e52f9cb722a069a6b2785331284ab8c1). All proposed first-stage shifted spokes are then original nonedges with at least three old common neighbors: they have their named b_j and, outside this one witness, at least two more old witnesses. Thus **none of those insertions works directly** in the genuine remainder, regardless of how large the grid is. This makes the gap in the argument precise: forcing many private tips is possible; finding a legal page-retirement or vertex-switch repair remains necessary. The argument does not establish either limit in Erdős #600.
