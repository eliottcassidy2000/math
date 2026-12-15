# Three coefficient primes suffice for NP-complete unit-price comparison banks

This closes the open unit-price case in the [three-primary weighted reduction](https://github.com/eliottcassidy2000/math/blob/8c3b7faca81ae55f187351200b55b8b2981565f4/research/witt-clock-bundled-comparison-three-primary-hardness.md). In the [threshold-connectivity model](https://github.com/eliottcassidy2000/math/blob/7e5914e30fff32254ebfc922fe936882c69b83fb/research/witt-clock-exact-overlap-graph-threshold-connectivity_20261215.md), select edges of a given allowed-pair graph so that the chosen edges induce a connected graph on each primary support. All comparisons have price one. The label on a chart below is a squarefree divisor of 30, so there are only the three primary supports 2,3,5 and no higher prime-power conditions. The construction uses both single and double primary supports as well as the full support. It does not claim hardness when all chart pairs are allowed, or when double-prime chart orders are forbidden.

## The four-edge scaffold can force itself without another prime

Reduce from [perfect three-dimensional matching](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) on three parts of size q and m allowed triples; if an element belongs to no triple, handle the immediately negative instance separately. Index the three coefficient primes cyclically by i,j,k, and use a chart's set of indices to specify the primes in its order.

* Make a root o and a chart x_t for each triple, all carrying {i,j,k}. The only optional edges will be o–x_t.
* For each primary k make a singleton anchor u_k carrying {k} adjacent to o.
* For each element of part i make its hub h carrying {i,k}, where (i,j,k) is cyclic. Attach h to u_k.
* For the occurrence of that element in triple t, replace the old direct scaffold link by a new private path

      x_t — a — b — c — h,
      labels: full, {i,j}, full, {i,k}, {i,k}.

  Thus a,b,c are private to this occurrence. Include no edges beyond those listed.

Look at this path in the **auxiliary j-support**: x_t–a–b is a pendant path rooted at x_t. Both its edges are bridges of that support, regardless of which optional edges are used. In the **auxiliary k-support**, b–c–h is an arm of a tree of occurrence paths with common hub h. That tree connects to the rest only by h–u_k. Both arm edges and h–u_k are bridges. The three o–u_k edges are also bridges on their own supports, since each u_k leads to the corresponding auxiliary hub trees and nowhere else. These forced edges use no ancillary coefficient prime. The key is that the middle overlap chart b carries both auxiliary primes but the adjacent charts cut each auxiliary path at a different place.

All forced edges belonging to other gadgets appear in primary support i only as pendant branches of one of two kinds: a short j-type path at a single x_t, or an auxiliary k-type hub tree hanging from o through u_i. They never connect two distinct x_t's or connect x_t to o. The forced edges of the i-gadgets themselves group each x_t with its part-i hub. Therefore after contracting the forced scaffold in support i, the graph consists of the root component and q hub components. Choosing o–x_t joins the root to the hub for that triple's i-coordinate, in all three supports simultaneously.

There are M=12m+3q+3 forced edges. A unit-price bank of size at most M+q exists iff at most q of the optional triple edges cover every element in every part. Each triple covers exactly one element of each part, so this is exactly a perfect three-dimensional matching. Construction and verification are polynomial, and the decision problem is in NP by three graph-connectivity checks. The earlier [two-primary matroid algorithm](https://github.com/eliottcassidy2000/absolute-shtuka/commit/0c3aca1e323bdd8532509d940e5cccb25f9413a4) thus has a sharp boundary even at equal prices. The [archived marked-boundary work](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/05-knowledge/results/metagraph_owned_boundary_frontier_20261023.md) suggests the same useful distinction between shared and private ports; it does not assert this reduction.

I checked three small matching instances, including a fully supported negative one, over every one of their 52 optional edge subsets combined. Every forced edge tested as indispensable even with all optional edges present, and primary connectivity matched exact element coverage. This is selection complexity for the comparison bank, not a hardness claim about reading the Lean dependency, about repair with a given bank, or about polynomial hierarchy noncollapse.
