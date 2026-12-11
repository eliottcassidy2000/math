# Palette pants and Fermat multiplier channels

2026-12-11. Combines the [literal tetrahedral pants](pair_of_pants_four_vertex_tilings_20261127/README.md), [Fermat circulant rigidity](../../01-canon/theorems/THM-4644-fermat-primes-rigid-circulant-tournaments-wieferich-orbit-explosion.md), and the [odd-polygon trace compiler](odd_polygon_golden_trace_compiler_20261208/README.md). This is the finite-color layer of the marked comparison, distinct from the Tate degeneration data.

## Three cuffs with p states each

Give an oriented cuff an additive label in F_p, with reversal changing its sign. One pair of pants has joint tensor 1_(a+b+c=0) in outward conventions. Glue an outgoing cuff to an incoming one by summing over its label and using opposite signs on the glued ends. For any connected pants graph with E internal cuffs and V pants, the result for fixed external labels is exactly
```
p^(E−V+1)  if their total outward label is zero,
0          otherwise.
```
The internal labels satisfy the signed incidence system. One solves it along a spanning tree, leaving one free variable per off-tree edge and just one overall conservation equation. The same spanning-tree proof works over Z and shows the incidence cokernel has no torsion beyond the one free total-sum obstruction. In particular this scalar tensor gives coherent rebracketing but has *no integral defect to read*. To model the arithmetic comparison one needs the actual lattice modifications and the archimedean norm, not just this flat cuff tensor. This cleanly separates the three-cuff geometry from a putative absolute shtuka.

## Prime odd clocks and p-option circulants

Let ell be an odd prime clock order and write ell−1=2^a m with m odd. Let p be an odd prime palette size, independent of ell. A skew circulant labeling is a function g on F_ell^× with values in F_p and g(−x)=−g(x); its arc i→j records g(j−i), with zero retained. Multipliers come from F_ell^×. For a subgroup H of order d, an H-fixed labeling is constant on multiplicative cosets. If d is odd, negation exchanges cosets in pairs, so the number of fixed labelings is p^((ell−1)/(2d)). If d is even, H contains −1, and the only fixed labeling is the all-zero one.

It follows that the number of multiplier orbits is exactly
```
1 + (1/(ell−1)) sum_(d|m) φ(d) [ p^((ell−1)/(2d))−1 ].
```
The number of nonzero labelings of *exact* odd stabilizer order d is sum_(d|e|m) μ(e/d)[p^((ell−1)/(2e))−1]. Thus the odd-divisor terms give the extra perspective identifications one would lose if observing only doubling. The multiplier-orbit count is also the number of unrooted isomorphism classes among these **circulant** colored objects: an arbitrary isomorphism carries the prime-order translation subgroup into a Sylow ell-subgroup of the target automorphism group (the ambient symmetric group contains no larger ell-power). Conjugate it inside that group back to translations; it is then affine as it normalizes translations. Translation has no effect on g, leaving precisely the multiplier comparison.

For a Fermat prime ell the odd part m is 1, and every nonzero labeling has trivial multiplier stabilizer. The formula collapses to 1+(p^((ell−1)/2)−1)/(ell−1). Conversely if m>1 a nonzero H-fixed labeling exists for an odd nontrivial H by assigning opposite nonzero values to a pair of cosets. Thus within the skew p-option circulants, Fermat clocks are exactly the prime orders at which the *nonzero* profiles have no multiplier identifications. The all-zero channel must be separated: it always retains all multipliers. This extends the two-option perspective without treating a tie as an orientation, and does not show there are only five Fermat primes.
