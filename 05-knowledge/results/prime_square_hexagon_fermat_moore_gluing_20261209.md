# Square–hexagon gluing, Fermat square classes, and the first cubic Moore turn

December 9, 2026. Builds on the [prime hexagon and integral duality square](prime_hexagon_duality_square_twin_wheel_20261208.md), [arithmetic comparison and the 30/36 split](prime_hexagon_integral_square_20261208/README.md), [Platonic duality](platonic_dual_five_mixed_pollock_ogg_20261209.md), [Fermat–Pythagorean rail envelope](fermat_65_petersen_sign_envelope_ferrers_20261209.md), [Farey factor certificates](fermat_farey_edges_and_berggren_leg_fence_20261209.md), and the [Petersen half-trace model](half_trace_pythagorean_petersen_gluing_20261209.md).

## 1. A common 3D gluing cell, without confusing the two squares

Order four marked directions. Their 24 orders, with an edge for swapping neighboring positions, are the 1-skeleton of the 3D permutohedron. Its square faces are the commuting orders of two disjoint adjacent swaps; its hexagon faces are the braid on three consecutive positions. More concretely, the convex hull of the permutations of (0,1,2,3) has a facet for each proper nonempty subset of the coordinate positions, by constraining that subset to carry the smallest entries. The 4+4 singleton/complement facets have six orderings; the middle six facets have 2!·2!=4. The 8 hexagons and 6 squares are the truncated octahedron. These square relations together with the hexagon relations and the involutions give the Coxeter presentation of S4, so they control all changes of order. They do not compute any p-adic kernel by themselves.

There is also a precise finite degeneration when the labels' weights coincide. In the same subset facets the dimension is the sum of the dimensions of the two smaller orbits; a block contributes length minus one unless it is constant, in which case zero. Discard slices of dimension less than two. Up to reversal, the five nonconstant equality patterns give:

| Sorted representative | Polytope | Facets |
|---|---|---|
| (0,1,2,3) | truncated octahedron | 6 squares, 8 hexagons |
| (0,0,1,2) | truncated tetrahedron | 4 triangles, 4 hexagons |
| (0,1,1,2) | cuboctahedron | 8 triangles, 6 squares |
| (0,0,1,1) | octahedron | 8 triangles |
| (0,0,0,1) | tetrahedron | 4 triangles |

This gives a literal hierarchy with triangular, square and hexagonal cells. Its five nonconstant types are **not** the five Platonic solids. Also, forgetting which identical slots were used can erase a face without paying the integral price of repetition. For actual prime steps the old examples illustrate the distinction: 30 has the six distinct orders of (2,3,5), while 36 also has six orders but for (2,2,3,3), with a different swap graph. And 6 in (2,3,6) is an output supported at 2 and 3, not a third prime axis; (2,4,8) is three depths of one prime.

The exact Platonic passage uses a different operator: flag curvature and duality. A face–vertex pair (p,q) has flag-triangle angles π/2,π/p,π/q. The three planar equality cases are (3,6),(4,4),(6,3). On the triangular-faced axis p=3 the three positive-curvature choices q=3,4,5 give tetrahedron, octahedron, icosahedron. Taking polars gives the same tetrahedron and adds the cube and dodecahedron. This is the forced 1+2+2. [Farey maps modulo n](https://arxiv.org/abs/1803.08851) provide the actual modular cusp models at levels 3,4,5; the prior [prime-cycle surfaces note](prime_cycle_surfaces_20261207/PRIME-LINKS.md) gives their marked spinor coordinates. There is no 5-to-5 correspondence between all known Fermat primes and those solids. The division into spherical (2,3,5), Euclidean (2,3,6), hyperbolic (2,3,7) is the flag curvature, not a statement that the 2-, 3-, and 7-adic residue legs commute any less.

## 2. How the integral square acts through the distinct-prime hexagon

For R_N=Z/N use the perfect linking form xy/N mod Z. With N=p^a M and (p,M)=1, its CRT restriction at p is multiplied by M^(-1), and its restriction to the q^c-summand (q^c||M) by (N/q^c)^(-1) modulo q^c. Reduction r:R_(p^b M)→R_(p^a M), b≥a, has adjoint iota equal to multiplication by p^(b−a), not a slotwise identity:

* On the p-summand it is the usual depth inclusion; r iota=p^(b−a), measuring the repeated-prime carry.
* On any spectator q^c it is multiplication by the **unit** p^(b−a). This is forced because the new form coefficient on that summand is the old coefficient times p^(-(b−a)).

For a series of changes of depths, these spectator unit factors multiply along all routes. Thus swapping distinct primes gives the same adjoint after transporting the weights. The order hexagon can be flat and the integral carry itself still nontrivial. If one wants all forms at a fixed odd spectator q to stay in a common isometry class as independent depth variables increase, a one-step change of p is possible exactly when (p|q)=+1. Multiplication by a unit on a cyclic q^c module changes the form by the square of that unit, and a square root mod q lifts uniquely per choice of its sign to all powers. At 2 and depths at least 3 the corresponding unit test is p≡1 mod 8. This square-class test is distinct from the size of the p-primary derived overlap. It shows exactly why replacing the transported forms by the same normalized trace at every corner can break an otherwise cartesian base change.

## 3. An exact Fermat sign graph and a hidden nonsquare pair

Write F_i=2^(2^i)+1. For j>i, F_j≡2 mod F_i. On the five known Fermat primes, the linking-form square-class sign on the i,j edge is therefore (2|F_i), and symmetry follows from reciprocity (the larger prime is 1 mod 4). It is negative exactly if i=0 or 1: those are the edges touching 3 or 5, including the edge 3–5. Triangles have negative sign product exactly when they contain **both** 3 and 5. Switching the two vertex signs at 3 and 5 in the abstract sign graph leaves a single negative edge, 3–5. This is a normal form for the sign bookkeeping, not a coordinate square root trivializing the actual local forms.

The same early-prime **Jacobi** signatures at a later Fermat entry are not a factorwise test. At F_5=641·6700417 each of 17,257,65537 has Legendre symbol −1 at **both** factors, giving Jacobi +1 but no square root modulo F_5. This is a literal pair of local obstructions disappearing in a coarse product. The residue directions 3 and 5 split their negative signs between the two factors (3 negative at 641; 5 negative at 6700417). For contrast, on the two prime factors 274177 and 67280421310721 of F_6, 17,257,65537 are squares at both. So the observed F_5 obstruction cannot be promoted into a uniform exclusion using just that fixed prime bank. The replay checks the symbol table; the prior [Farey certificate](fermat_farey_edges_and_berggren_leg_fence_20261209.md) derives rather than assumes the two Pythagorean orientations at F_5.

## 4. Counting the actual square loops in the Pythagorean Moore envelope

Let N have s distinct odd prime-power blocks q_i all over primes 1 mod 4. In the prior envelope K={u:u²=1} supplies the outer rail steps, S=rK={u:u²=−1} supplies the inner rail, and a spoke joins equal labels on the rails. The CRT direction vector has s independent signs, not one sign per repeated prime layer. Repetition changes the cycle length/precision in that coordinate, not the number of signs. Via the Gaussian factor choice this is the same 2^(s−1) primitive Pythagorean orientations modulo overall sign, with degree 1+2^s for the two-rail envelope. With one direction pair and N=5, the ordered offsets 0,±1,±r exhaust the other rail within two moves; this is exactly the step from C5 to degree-three Petersen. When s increases from 1 to 2 the symmetric envelope becomes degree five, but that is *not* a third cubic Moore graph.

**Exact four-cycle count.** Each rail is isomorphic to the direct (categorical) product of cycles C_(q_i) via CRT; an edge moves by ±1 in every coordinate. In one coordinate, the ordered sum of two signs has multiplicities 1,2,1 at −2,0,2, distinct mod q_i. Thus ordered closed four-walks per vertex are 6^s. With d=2^s, d² backtrack by returning to the initial vertex in the middle, d² revisit the first neighbor two steps later, and d satisfy both. What remains gives oriented simple four-cycles. Four-cycles using two spokes would require a common rail step in K∩S, which is empty; four spokes alone cannot be a simple cycle. Thus the full two-rail envelope has exactly

    N/4 · (6^s − 2·4^s + 2^s)

unoriented four-cycles. It has none for s=1, exactly 2N for s=2, and 24N for s=3. This quantifies when new independent CRT signs force the commuting squares that prevent Moore saturation. For the old 65 rehearsal the count is 130, with 65 on each rail.

**Exact rail odd girth.** It equals Q=max_i q_i, even when there are repeated prime depths. For an odd closed rail walk of length below Q, the sum of signs in the maximum coordinate would be nonzero odd, less than Q in absolute value, so cannot vanish mod Q. Conversely, at length Q choose all steps +1 in the maximum coordinate, and choose a sequence of Q signs of total q_i for each other coordinate; q_i≤Q and both are odd. CRT makes these into allowed simultaneous steps. The maximum coordinate visits Q distinct vertices before closing, so the cycle is simple. This is an exact way to separate two effects: enlarging prime support changes the four-cycle count per site, while repeating a prime can lengthen the first odd cycle without generating any new sign axis. The statement is about a single rail's odd girth, not the odd girth of the full envelope.

## 5. What should be retained in the next construction?

Use the permutohedral cells for comparison of orders, the depth square for actual integral overlap, and the transported unit multiplier for compatibility of the local dualities. Skipping any one can give a false affirmative: same six orders but wrong swap graph (30/36); same global Jacobi sign but wrong local forms (F_5); same rail degree but different first odd cycle (prime powers). In the [Gestalten setting](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) these are explicit tests a candidate local gluing can be made to pass. They do not construct the global shtuka, prove a Pollock bound, or rule out a sixth Fermat prime.
