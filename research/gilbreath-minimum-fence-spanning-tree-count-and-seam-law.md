# Kirchhoff counts and named edge probabilities for the 61 optimal fences

[Euler's repair filtration](https://github.com/eliottcassidy2000/math/blob/54c893cb6dc7fb602e217102b68fc1753a06bb59/research/euler-gilbreath-minimum-fence-repair-filtration.md) gives minimum spanning cost 152 for the [61 optimal span-200 fences](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md). The number of spanning trees attaining this cost is exactly **6507746990230213245546399667322880**. Vertices and hence edges are named; no symmetry quotient is taken.

For each weight, contract all components connected at lower weight, retaining parallel edges and dropping loops. An optimal tree must span every connected component of this quotient at that weight: if it does not, add a missing same-weight edge joining two of its pieces and remove a heavier edge on the resulting cycle. Conversely, a choice of one spanning tree per quotient component at every weight gives a connected acyclic tree meeting every threshold bound. This is a bijection; choices are independent and uniform for a uniformly chosen optimal spanning tree.

| Weight | Quotient component sizes >1 | Kirchhoff factors in size order |
|---:|---|---|
| 2 | 3, 4, 10, 18, 24 | 1, 4, 64, 35846737920, 22799473113563136 |
| 3 | 2 | 6 |
| 4 | 2 | 4 |
| 6 | 2 | 36 |
| 8 | 2 | 1 |
| 10 | 2 | 6 |
| 13 | 2 | 6 |

The higher weights are two-component joins, so each named joining choice is uniform and independent of all other weights. In particular Euler's six final attachments occur with probability 1/6 each. The unique weight-eight join is forced.

The previous four-mark charts now give quantitative predictions for individual two-prime changes:

- **Full 24-chart:** every edge has probability **23/72**. Left and right permutations act transitively on edges, and each spanning tree uses 23 of the 72 total edges.
- **Restricted 18-chart:** 36 edges either move prime 67 or move mark 66 (never both in a *valid* move). Each appears with probability **239/630**. The nine other edges appear with probability **13/35**. The distinction is genuine even though the graph is regular. Counts for a particular edge come from contracting that edge in its quotient component: spanning trees containing it correspond to spanning trees of the resulting multigraph. The respective exact cofactors are 13599000576 and 13314502656. As a check, 36·239/630 + 9·13/35 = 17.

This transfers the named seam idea in the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): contract connectivity for the cost filtration, but keep parallel *named* joins for the tree law. The repair distribution does not say that an optimal progression ever contains the eleven protected primes.

## Exact replay

Append this to the [census replay](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) (uses its A, D, P). The determinant routine is fraction-free elimination on a reduced connected Laplacian, so its leading pivots are nonzero.

```js

if(total!==6507746990230213245546399667322880n)throw Error("tree count");
console.log(out,prob,String(total));
```
