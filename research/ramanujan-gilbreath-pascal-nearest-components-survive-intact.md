# Truncation deletes whole Pascal nearest-neighbor components

Combine the [nearest-pair equality classification](https://github.com/eliottcassidy2000/math/blob/555d8ca7555d34344ab998de10fcb477b640056f/research/littlewood-gilbreath-pascal-nonproduct-nearest-neighbor-spectrum.md) and [nonproduct survival criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/22d42e94bd02156a287a1d6cb513a24f06060ba4/research/gilbreath-pascal-first-nonproduct-lifetime-exact-census.md). Let 2≤j<r and a=2^(j−1). Join first nonproduct shapes at lower-cube coefficient distance a. At width 2^r+t and budget 3a+1, restrict the graph to lower shapes that keep 2^(r−j) outputs by cancelling the upper constant. This cutoff deletes whole components, never fractures one.

Let E be the number of singleton addresses 2^i≥t, for 1≤t≤2^r. The surviving graph has

* C(E,j)[2^(r−j)−t−(E−j)] copies of K_j (zero if E<j);
* C(E,j+1) copies of J(j+1,2), the line graph of K_(j+1).

At r=7,j=3 the 1,365 shapes are 385 triangles and 35 octahedral graphs. At t=8 there are 28 triangles and one octahedron; at t=15 just one triangle. At t=16 the graph is empty. The octahedron comes from the six tetrahedral edges, opposite vertices corresponding to disjoint edges.

## Proof

Write a lower shape as P_S(1−x_u−x^W), with |S|=j−1, S,u,W mutually disjoint, and P_S the product of 1−x_i over i in S. The nearest-pair theorem says edges swap a core coordinate with the singleton, leaving the other monomial W invariant. For |W|≥2, the invariant is (A,W) with A=S∪{u}. All j choices of u are mutually adjacent. If both marks are singletons, a shape is an unordered pair on B=S∪{u,w}; adjacency means changing one member of the pair, giving J(j+1,2). There are no edges between the two types.

The extra coefficient cancels the upper apex; survival means every nonconstant lower coefficient has address ≥t. It suffices to check the individual core and singleton bits and the full address of the other mark: other support addresses are unions of such disjoint sets. Thus the test depends only on the component invariant, not the vertex. For a fixed eligible A, all t masks with addresses <t avoid A. Of 2^(r−j) total masks avoiding A, subtract those t masks and the E−j remaining singletons to count the allowed nonsingleton W. Choosing eligible B counts the Johnson components.

The output distance within each clique is 2^(r−j+1−|W|). In a Johnson component, all distinct outputs have distance 2^(r−j), even when their marked pairs are disjoint: on B the only nonzero values occur at the empty mask and the marked pair, and all other bits are free. By contrast coefficient distance is a for intersecting pairs and 3a/2 for disjoint pairs, because the support consists of all submasks of B except those containing the pair and the signs equal (-1)^degree on every retained mask. The cutoff and distances apply over every field, not to actual prime gaps.
