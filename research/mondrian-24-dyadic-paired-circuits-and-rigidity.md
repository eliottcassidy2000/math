# The 24 Mondrian tiles carry disjoint dyadic circuits

Source: [published exact coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv). This note concerns the structure of the witness, not a second proof of the global 24-piece minimum.

## Two graphs, one edge per tile

For the horizontal-coordinate graph X, collapse each maximal connected vertical wall segment to a vertex. A tile is an edge from its left wall to its right wall. The horizontal length w is a potential difference; the height h is a conserved flow at interior walls (both sides partition the same segment). The boundary supplies total height H. The Y-graph exchanges the roles. Divide coordinates by the same unit throughout an axis, and keep the source and sink marked.

An equal-area realization at fixed canvas size is rigid on its marked graph. Fix the source and sink x-potentials, and maximize Σ log(x_v−x_u) over positive drops on all edges. The Hessian on zero-boundary perturbations is −Σ(δx_v−δx_u)²/w², strictly negative since the graph is connected. Conservation of flows C/w, where C is the common area, is exactly the critical point condition. Thus there is at most one solution for the widths. Apply the same argument to Y for heights. In a perfect partition even the unembedded oriented X-graph, with marked terminals, has no nontrivial automorphism: the automorphism preserves widths and hence heights, so cannot exchange distinct edges. It then fixes every vertex. In particular, the 24 pieces are not an S₄ orbit.

## Dyadic paired-circuit lemma

Let C be the common integer area. In X, keep the edges with minimum height valuation b = min_e v₂(h_e), equivalently maximum v₂(w_e) = v₂(C)−b. Then:

1. After scaling the height flow by 2^b and reducing mod 2, its support is exactly the kept edges. Every interior vertex has even degree there, and the two terminal degrees are even iff v₂(H)>b. In that case the support splits into edge-disjoint simple circuits.
2. The kept graph is bipartite, even though dividing *all* x-coordinates by that width power may not make sense. On each closed walk using only kept edges, telescope the signed widths, divide by their common power of 2, then reduce mod 2. The walk has even length.
3. A perfect partition has no parallel edges in either graph: they have equal width in X (height in Y), hence equal shape. So the closed circuits in (1) have length at least four.
4. Apply the dual construction to Y. Its minimum-width edges cannot overlap the minimum-height edges of X unless all width valuations are constant, because min height picks max width valuation. Hence a witness with nonconstant width valuations and both boundary flow valuations above their minima needs at least eight distinct marked tiles just for the first dyadic layer. This is a conditional count, not a universal lower bound of 24.

For the published integer witness, X has 14 vertices and Y 13, with 24 edges in each. The minimum height valuation is 1 while v₂(H)=4; the minimum width valuation is 0 while v₂(W)=8. The leading X layer is exactly the six-cycle formed by the two directed paths `1,2,3` and `23,20,24` between the outer walls. The leading Y layer is exactly the four-cycle formed by `11,14` and `12,18`, between horizontal levels 3282 and 10450. These use ten disjoint tiles. Replay: for either set of marked source coordinates, group sides by wall coordinate, union touching intervals, build edges by tile index, and keep the tiles with maximal power of 2 dividing the corresponding potential drop.

This is a first-bit certificate: unlike the full contact ledger, it pairs a conservation check with a potential check. At odd p, mod-p conservation still holds, but the unit labels must be retained; the support need not consist of even circuits. For advancing the cutoff, a natural target is to combine these labeled layers across primes with the fact that X and Y share the *same* tile identity. A count of the two graphs separately does not preserve that constraint.

## Which 24s really share a mechanism?

- **Four-label symmetry.** The 24 chambers of the A₃ braid arrangement are the 24 linear orders of four labels, i.e. the labeled transitive tournaments on four vertices. PGL₂(F₃) acts sharply 3-transitively on the four points of its projective line, identifying it with S₄. The 24 proper rotations of a cube also give S₄, via its four long diagonals. These are genuine dictionaries.
- **A different group of order 24.** SL₂(F₃) is a double cover of A₄, not another S₄. It has a unique involution (−I), whereas S₄ has nine. The tetrahedral comparison distinguishes projectivizing from doubling.
- **Arithmetic.** gcd{n²−1 : n>1, gcd(n,6)=1}=24: odd squares are 1 mod 8, and units mod 3 square to 1; n=5 attains 24. This is the fixed-divisor version of the 1/8-wedge plus mod-3 wheel. Also, 24=2³·3=6·4=12·2: the former expresses the CRT split, the latter do not by themselves identify a group action.
- **Modular forms.** Dedekind eta begins with q^(1/24), so its T-multiplier has order 24, and η²⁴=Δ, the weight-12 discriminant. This is a cusp periodicity mechanism, not the order of the Mondrian symmetry group.
- **Lattices and topology.** The Leech lattice has rank 24; a K3 surface has topological Euler characteristic 24 (Betti numbers 1,0,22,0,1); in the shuffle of the four-vertex tournament there are instead 24 permutations. These are distinct invariants. A theorem transporting an invariant, not the shared numeral, is what would connect two such appearances.
