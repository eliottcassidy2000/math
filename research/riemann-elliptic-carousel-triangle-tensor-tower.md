# The directed triangle tensor of an elliptic carousel

This is a finite, exact example of the resource model in [Pengbin Feng, *Arithmetic Tensor Geometry and the Cost of Sharing Information*, §§1–3](https://arxiv.org/pdf/2612.21913v1). Wire capacity below means local **linear** tensor restriction over the complex numbers, not a classical interactive protocol. The previous [carousel/tower](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-recaman-carousel-local-halting-automorphism-tower.md) retained a marked successor; the [Tate exchange note](https://github.com/eliottcassidy2000/abstract-structures/blob/b87bdebd394e4cdf972ec89359cf2f35e9a55773/abstract-concepts/tate-exchange-and-tournament-splice-bit-cost.md) distinguished an exact rank from its degeneration; the [Paley(7) torus note](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-paley7-torus-heawood-riesel-mondrian.md) used cyclic faces. Here the triangle constraint actually changes the regularized resource budget when one forgets the orientation. The carousel below is not Paley(7).

## Closing the triangle

In the carousel on the additive cyclic group of odd order m=2r+1, let the positive differences be 1,...,r. Three directed increments d1,d2,d3 close a directed triangle exactly when their sum is m. In deficit labels i=r−d1, j=r−d2, l=r−d3, this gives the tensor T_r with entry 1 precisely at i+j+l=r−1 (all indices in 0,...,r−1). Each such triple gives one rooted directed triangle for each starting vertex. Each flattening has rank r: its r rows are nonzero with pairwise disjoint supports. The sum test is also the coefficient of degree r−1 in the product of three polynomials truncated at degree r. Thus the three-leg tensor is the multiplication tensor of C[X]/(X^r), paired by the coefficient of X^(r−1).

Let z run through the rth complex roots of unity and v_z(t)=(1,zt,...,(zt)^(r−1)). The rank-at-most-r polynomial expression
`(1/r) Σ_z z^(−r+1) v_z(t)⊗v_z(t)⊗v_z(t)`
equals `t^(r−1)(T_r+t^r U)`, by filtering exponents modulo r. Here U is the indicator of degree sum 2r−1 (possibly zero). Thus border rank is r. More importantly, evaluate `(T_r+s U)^⊗k` at k+1 distinct nonzero s; each evaluation has rank at most r^k, and polynomial interpolation recovers its constant term. This proves the fully exact tensor-power bounds
`r^k ≤ rank(T_r^⊗k) ≤ (k+1)r^k`.

## Sharp triangle-wire price

If the three wire dimensions are A,B,C, the three local flattening ranks are at most AB, BC, CA. To synthesize T_r^⊗k the sum of log2 wire dimensions must therefore be at least (3/2)k log2 r.

Conversely, let D=(k+1)r^k and M=ceil(D^(1/3)). Share each of three M-valued indices along a different two-edge spanning tree of the triangle, imposing equality at its central vertex by a local linear map. Every wire carries exactly two indices. This produces the unit (shared-label) tensor of size M^3, which by local linear maps produces any tensor of rank ≤D. It costs 6 log2 M, up to constant rounding if bit counts must be integral. Consequently the exact synthesis price divided by k tends to (3/2)log2 r. More generally unequal wire prices would be a separate optimization.

If the three signs are forgotten and all increments of the group are allowed, the closure tensor is 1[x+y+z=0 mod m]. The character sum gives rank at most m, and disjoint-row flattenings give rank exactly m, also for all powers. The same wire argument gives regularized price (3/2)log2 m. This comparison enlarges the target support and the local alphabets; it does not say that forgetting a bit raises the cost of a fixed tensor.

## One elliptic example and its tower

Over F_3 take E: y²=x³−x+1. The affine polynomial has partial derivative 1 with respect to x; the projective point at infinity is also smooth. Every x in F_3 has the two ordinates ±1, so with infinity the group has prime order seven. Choose a nonzero point P and direct the differences P,2P,3P. The six allowed deficit triples are permutations of (2,0,0) or (1,1,0). The prices above are (3/2)log2 3 versus (3/2)log2 7 bits per copy.

The tournament itself identifies the successor (the unique source within a vertex's transitive out-neighborhood), so its exact arc-preserving group consists of translations C7. Inversion is an anti-automorphism; preserving or globally reversing all arcs gives the dihedral group D14. Its ordinary Aut is the 42-element affine group F7 ⋊ F7^×: the order-seven subgroup is characteristic, a translation generator can map to any nonzero translation, and a reflection can map to any reflection. For the affine group the unique order-seven Sylow subgroup is characteristic. An automorphism fixing that subgroup pointwise fixes each quotient multiplier because the action on it is faithful. It sends a generator of the multiplier subgroup to an element with the same multiplier; the translation term is removed by one inner conjugation since the multiplier is not 1. Conjugation by a multiplier first accounts for any action on C7. The affine group has trivial center, so the canonical tower starting at D14 is complete at the next rung.

The new affine multipliers preserve the full closure tensor but only ±1 preserve or reverse the marked orientation. For instance multiplication by 2 sends the directed closing triple (1,3,3) to the signed closing triple (2,−1,−1). Thus the ordinary next group acts on the unmarked arithmetic constraint but not on its directed restriction. No assertion is made about geometric automorphisms of E, rational ranks, or cryptographic problems.
