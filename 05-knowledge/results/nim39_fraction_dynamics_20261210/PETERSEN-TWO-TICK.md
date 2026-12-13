# Two binary updates recover the five Petersen triples

**PROVED.** Give each edge of the Petersen graph one bit. In a simultaneous update replace each bit by the XOR of the bits on the other edges touching either endpoint. Start from a single lit edge. After two updates precisely twelve edges are lit. The three dark edges are the original edge and the two other perfect matchings of the same four labels. All further updates preserve that pattern. The five disjoint triples are therefore observable from ordinary incidence with neither labels nor a choice of rotor.

![A marked cycle, its fifth power, and Petersen two-tick responses](petersen-fifteen.png)

## The two-tick invariant on a Moore graph

Let G be a finite simple regular graph of diameter two, girth five and degree d. Write A for its vertex adjacency, B for its unoriented vertex–edge incidence matrix, and L for the line graph adjacency, with entries in the binary field. Distinct adjacent vertices have no common neighbor, and distinct nonadjacent vertices have one. Over the integers this gives the Moore identity A²=(d−1)I−A+J, where J is the all-ones matrix. Over the binary field L=BᵀB, BBᵀ=dI+A and BᵀJB=0. Sandwiching (dI+A)² between Bᵀ and B gives

**L³=L²+(d+1)L** over the binary field.

For odd d each initial condition is fixed after at most two ticks. For even d the update on its image satisfies L²+L+I=0, so every nonzero image has period three. The even-degree diameter-two example is the pentagon. The degree-two family of Moore graphs with *variable* diameter consists of all odd cycles; the displayed identity uses diameter two.

**The cubic example is singled out by collisions.** Among odd-degree diameter-two Moore graphs, two different edges have equal responses after two ticks if and only if d=3. For the forward direction the diagonal of L² is zero since each edge touches 2(d−1) others. For incident edges the corresponding entry is d−2, odd. For disjoint edges it is the number of connecting edges between their endpoints, either zero or one by girth five. A pair e=uv, f=xy with equal columns must therefore be disjoint with no connecting edge. Each of the d−1 other edges uz has response one to e, hence must have response one to f. This requires z to be a common neighbor of u with x or with y. There are only two such choices, giving d≤3. The cubic case and its full collision classes follow below. This argument covers a hypothetical Moore graph of degree 57 as well.

## An explicit formula on fifteen sites

Realize Petersen vertices as two-element subsets of five labels, adjacent when disjoint. Each edge e thus covers four labels and omits one, m(e). Let C be the five-by-ten label–pair incidence matrix. Over the binary field I+A=J+CᵀC on pairs, since two equal pairs intersect twice and disjoint pairs do not intersect. The column of CB at e is the complement of the singleton m(e). Its dot product with the column at f is the parity of a set of size four or three. Consequently

**(L²)ₑ𝒻 = 1 precisely when m(e) ≠ m(f).**

On a general bit vector the output is constant on each triple, and its five values have even total parity. Conversely every such output occurs, so rank L²=4. The incidence of a connected graph spans all even vertex vectors, a space of dimension nine here. Bᵀ kills the constant vector, which is even on ten vertices, giving rank L=8. The time bounds are attained. Equivalently the fixed subspace has dimension four and the zero-eigenvalue part has four Jordan blocks of size two and three of size one.

The omitted-label construction gives a matching between every two triples in the line graph. For triples omitting i and j, an edge of Petersen in the first triple has exactly one of its duads avoiding j, which is the unique duad it can share with an edge of the second triple. Add both vertical neighbors in each triple. The new adjacency is D=L+V, with V consisting of five copies of J₃+I₃. Every cross-block of L is a permutation matrix, so L and V commute and V²=V. Hence **D²=J₁₅+I₁₅**. Adding just those five triangles changes the stable binary rank from four to fourteen. D acts as an involution on the even vectors and kills constants. This applies to the unedited fifteen-point patch of the [determinant host](../../../research/erdos600_determinant_petersen_macroscopic_trade_20261213.md).

## Which choices produce the long cycle?

The partition has a canonical description under all label permutations. Giving the five labels an orientation reduces symmetry to A₅. Its action on the fifteen edges has stabilizer the four-group V₄. Its equivariant permutations are N(V₄)/V₄=A₄/V₄, a cyclic group of order three. A generator r rotates each recovered triple. A five-cycle h on the labels commutes with r. Set g=hr². Then g has one orbit of length fifteen, since it moves the five triples cyclically and g⁵=r rotates each triple. In particular g⁵ has five triangles. Restoring all S₅-label permutations loses the rotor orientation. Following the incidence matching around a chosen label pentagon gives cycles of lengths five and ten. The fifteen-step permutation above uses different transport. [Incidence transport](PETERSEN-CIRCLES.md) · [Modular realization](OGG-PETERSEN-TORSION.md)

The additive automaton on a chosen cycle with shift g sends a bit vector to (I+g) times it. At dyadic generation 2ʲ the update is I+g^(2ʲ). A full 15-cycle has four distinct dyadic snapshots, since 2 has order four modulo fifteen. Its fifth power has two, since 2 has order two modulo three. These time series differ from the intrinsic two-tick stabilization even on the very same fifteen sites. On a line this shift rule produces Pascal parity; its weighted projection onto the cover of 78,557 is computed [here](SIERPINSKI-CLOCK-78557.md).

Reproduce the ranks, partitions and the Hoffman–Singleton control with `python3 05-knowledge/results/nim39_fraction_dynamics_20261210/petersen_two_tick.py`.
