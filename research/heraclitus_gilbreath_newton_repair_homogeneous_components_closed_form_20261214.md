# Closed component count and diameter for the unpinned Newton repair graph

This specializes [Shannon's exact dyadic geodesic and pinned-subtree DP](https://github.com/eliottcassidy2000/math/blob/98a8b85d908df070bced112e7425ffdd94956eb7/research/gilbreath_newton_repair_graph_geodesics_dyadic_packing_20261214.md) to full, unpinned period 2^m. It gives a closed component count and diameter from the digits of the order, without enumerating repairs or running a tree DP. These are metrics on minimum supports, not on the integer prime chart.

Let W be the minimum support weight, the power of two with exponent the number of product (zero) bits. At bit t, put P_t=2^(number of lower product bits). Every repair has P_t active subtrees at that level, each of weight W/P_t. A choice (one-bit) level is locked at budget k precisely when W/P_t>k. Write L for the sum of P_t over locked choice levels and U for the sum over all choice levels.

**There are exactly 2^L isomorphic components, each with 2^(U−L) vertices.** In an edge, a locked choice cannot change unless an ancestor was changed; any such choice ancestor would cost at least as much, also exceeding k. Therefore all those decisions are fixed within a component. Conversely, once those decisions agree, the first-difference jobs each cost at most k, so single switches connect the fiber. The locked choice levels precede the unlocked ones because W/P_t is nonincreasing. They therefore define exactly a prefix of the choice itinerary, with P_t independent decisions at each locked level. Tree symmetries interchanging the two equal choice branches carry any locked itinerary to any other and preserve the edit metric. The total number of supports is 2^U by the same count.

**The component diameter is zero if every choice is locked. Otherwise let q be W/P_t at the first unlocked choice level. The diameter is**
```
ceil((W/q) / floor(k/q)).
```
At that level all W/q blocks have weight q, and entire blocks can be changed to their target supports in groups of floor(k/q). For equality choose endpoints taking opposite branches at all those first-unlocked choices. The geodesic theorem then supplies exactly W/q indivisible jobs of weight q. This also gives explicit diametral pairs. Pins and forbidden leaves can break the homogeneity and should use the general DP instead.

At period 64 and order 20, k=6 gives q=4, W=16, one component and diameter 4. At period 16 and order 10, k=1 gives q=1, W=4, four components, each of size 16 and diameter 4. Choosing opposite branches at any of the four unlocked binary decisions exhibits the ordinary cube metric there.

Exact independent replay: build both choice branches at every one bit and all disjoint unions at every zero bit. Count graph components and take the largest finite distance by BFS using popcount(A xor B)≤2k for adjacency. All 120 (period, order, positive budget ≤W) cases for periods 2, 4, 8, and 16 matched both formulas.
