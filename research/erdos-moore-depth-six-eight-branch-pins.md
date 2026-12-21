# One pin per component permits eight branches: at most 2,809 ties

Assume a degree-57 diameter-two Moore graph. Improve the [seven-branch bound of 2,857](https://github.com/eliottcassidy2000/math/blob/98cc6d70912313819df35693d1326d203c4a6ac2/research/erdos-moore-depth-six-seven-deleted-branches.md) by selecting eight branches at any root o. Their 448 leaves induce a 7-regular cover of K8: each pair of leaf branches is joined by a perfect matching, as follows from girth five and degree 57. Call the union U. If it has c components, leave one representative leaf (a pin) in each component, deleting the remaining leaves L. This keeps depth six and gives exactly 2,801+c ties from the retained tree, where c≤8.

Let K=15P=7I−A+J/65, where P projects onto the −8 eigenspace. On U, 7I−A is a Laplacian, with kernel the component constants. Its restriction to L is positive definite because every component has a pin. Thus the retained tree has full projected rank: if a +7 vector is constant on the retained labels, subtracting that constant places it in ker P with support L, and hence it vanishes.

For each descendant cut S we need P1_S outside the span of deleted columns. The four cases are:
1. A retained pin v has a positive-definite K restriction on L∪{v}. The Laplacian kernel there has just one component constant, and J removes it.
2. If v is outside U, a dependence would give g in ker K supported on L∪{v}, with g_v nonzero. The root o is adjacent to no leaf, so (Kg)_o=0 forces sum g=0. The parent of v has no neighbor in L and then forces g_v=0.
3. For a selected center b, the descendant set consists of b and its retained pins, if any. A dependence would give g in ker K supported on U∪{b} with g_b nonzero. The row at any unselected center forces sum g=0, since it has no neighbors in that support. The row at o then forces g_b=0.
4. For an unselected center b, P1_S=−7P e_b−P e_o. The induced graph on L∪{b,o} is the pinned restriction disjoint from an edge. Its 7I−A restriction is already positive definite.

Now a generic rational −8 eigenvector vanishing on L has nonzero cut sums. Orient edges by the signs of its tree flow and weight them by its absolute flow. The weighted sum of (A+8I) projected edge relations vanishes. Each relation has mass 63, so the same positive common-displacement ties with one spare share at denominator 64 force the entire far-side affine kernel. Count: 3250−(448−c)−1=2801+c.

Every cover component has the same number of vertices over each of its eight branch labels, due to the perfect matchings. Its size is divisible by eight and at least 1+7+42=50 by girth five and degree seven. So it has at least 56 vertices and c≤8.

The degree-57 existence and depth-six 1,730 questions remain open. A nine-branch cover would have degree eight, and it would necessarily be connected by the global +7 Rayleigh bound on the constant-orthogonal space. But it is no longer the Laplacian case, so the pin argument does not directly extend.
