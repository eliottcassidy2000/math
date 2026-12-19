# Odd cycles, not just perfect matchings, price the marked layer problem

The [four-coordinate transport example](./absolute-shtuka-source-fractional-height-common-layer-test.md) has three perfect-matchings as its extreme layer laws. The [round-robin construction](./littlewood-absolute-shtuka-fractional-height-prime-simplex-one-factorization.md) uses that structure to force primewise conflict. But on a general marked board, perfect matchings are not enough to optimize the common law, even when the column masses are equal. Odd cycles enter at six coordinates.

## Exact layer polytope

Use n even coordinates, keep n−2 initial identity axes per layer, and add the fixed ordered columns 1 and y, with the y_j pairwise distinct integers. Then both columns increase rank on every layer. Name a layer by its missing pair ij; its determinant has magnitude |y_i−y_j|. Give each initial axis expected mass 1−2/n. Writing p_ij for the layer probabilities, the laws with these masses are exactly
```
p_ij ≥ 0,       Σ_(j≠i) p_ij = 2/n       for every vertex i.
```
Summing ensures total probability 1. After multiplying by n/2 this is the fractional perfect-matching polytope of the complete graph, or of any admitted subset of edges if layers are restricted.

Its extreme points have disjoint components that are single edges of weight 1 or odd cycles with all edges of weight 1/2. Proof: a degree-one vertex in the positive support forces its sole edge to weight 1 and its neighbor to have no other edge. In every remaining connected component all positive-support degrees are at least two. If the component has more edges than vertices, its unsigned incidence matrix has a nontrivial kernel and the weights can be perturbed in both directions. Otherwise it is a cycle; even cycles admit alternating perturbations, while an odd cycle uniquely forces weight 1/2. Conversely a component of either stated type has no nonzero kernel on its support and thus gives an extreme point.

In particular every optimum for a single linear charge (one prime valuation, a fixed weighted prime sum, or log determinant) has a common layer law of this form. Each single-edge component contributes actual layer probability 2/n; each odd-cycle edge contributes 1/n. The result does not allow each prime to choose its own optimizer when a common law is required.

## Six coordinates force the first odd-cycle correction

With n=4 an odd cycle would leave an uncovered vertex, so just the three perfect-matchings remain. At n=6 let q=3^k with k≥1 and take
```
y = (0,q,2q,1,1+q,1+2q).
```
The edges of valuation k are exactly the two triangles inside the two residue classes; all nine crossing edges have valuation zero. The common law uniform on the six triangle edges has the required missing probability 1/3 and expected valuation k. It is the *unique* optimal law, since reaching k requires avoiding the crossing edges and each triangle then has a unique feasible internal law.

Every ordinary perfect matching in the six-vertex board crosses the odd split, so its equal mixture of three layers has expected valuation at most 2k/3, and this is achieved. Thus even a mixture of ordinary perfect matchings loses at least (k/3)log 3 in the price of this one prime. The gap is unbounded on a fixed six-vertex shape. This is not a failure of the marked height inequality: averaging the underlying actual layer Gibbs transports still pays the common law. It is a failure of a proposed matching-only dictionary for the admissible law itself.

The two triangular components are the degree-two odd-cycle objects in this comparison, but the distinction is not geometric analogy alone: odd-cycle half-weights appear exactly because a local edge cover is feasible fractionally without any integral matching on that same support. At six vertices the missing information is the orientation-independent odd component, not just a sign or a relabeling.
