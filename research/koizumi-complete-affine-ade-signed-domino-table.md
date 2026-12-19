# Signed domino tilings at every bipartite affine ADE boundary

The supplied Koizumi preprint *Signed Domino Tilings and the ADE Classification*, Hexagon:2612.03977v1, Proposition 2.1, gives a spectral product for the signed count Z_G(n), with odd n and 2t=n−1 layers. Its §6 evaluates the affine E8 case and notes linear growth on suitable affine subsequences. The following completes the exact signed table for every connected bipartite simple graph of spectral radius 2, using the affine ADE classification.

Let u_j be the normalized Chebyshev polynomials from the source and put S_j(n)=∏_(k=1)^t u_j(2cos(πk/n)). By [Kamio–Koizumi–Nakazawa](https://arxiv.org/abs/2311.13597), S_j(n)=(j/n) for odd j and (j/2 / n) for even j, in Jacobi notation. The complete table is:
```
graph                     characteristic polynomial               Z_G(n) / [(-1)^t n]
C_(2m), m≥2               (x²−4)u_m²                             S_m²
affine D_l, l≥4           x² (x²−4)u_(l−2)                       S_(l−2)
affine E6                 x (x²−4)u_3²                           S_3²
affine E7                 x (x²−4)u_3 u_4                        S_3 S_4
affine E8                 x (x²−4)u_3 u_5                        S_3 S_5
```
The affine A graphs in the table are the even cycles. In particular **at every odd height n the magnitude is exactly 0 or n**, not just asymptotically linear on some good subsequence. For the E graphs the killed odd heights are the multiples of 3, of 3, and of 3 or 5, respectively. For the C and D rows they are determined by the common odd prime factors of n with m and l−2, respectively. The factor of 2 in the even-arm Jacobi convention does not change those zero sets.

## The characteristic-polynomial reductions

For an even cycle the Fourier modes give the two simple endpoints ±2 and the double copies of the roots of u_m. In affine D4, splitting off three zero eigendirections of the four-leaf star gives x³(x²−4), the table entry with u_2=x. For the other affine D diagrams the two pairs of leaves give two antisymmetric zero modes. On their orthogonal complement the adjacency is a path on r=l−1 vertices whose two outside edge weights are sqrt(2) and other weights are 1. Its characteristic determinant is (x²−4)u_(r−1): before the final weighted edge the leading k-by-k minor is u_(k+1)−u_(k−1), starting with k=1,2; the last step subtracts twice the preceding minor two steps back, giving the stated factor by the recurrence.

For a three-arm star with arm lengths a,b,c, expansion or Schur complement at the hub gives
```
x u_(a+1)u_(b+1)u_(c+1)
−u_a u_(b+1)u_(c+1) − u_(a+1)u_b u_(c+1) − u_(a+1)u_(b+1)u_c.
```
The triples (2,2,2) and (1,3,3) reduce respectively to x(x²−4)u_3² and x(x²−4)u_3u_4. The source's (1,2,5) is the E8 row. In the tiling product ∏x_k=1 and ∏(x_k²−4)=(-1)^t u_n(2)=(-1)^t n; all the remaining factors are path signs from the rectangle theorem.

## What the earlier structures contribute

- [Planar tilings versus Platonic curvature](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7): the finite-to-affine transition here is a **spectral** threshold, not the degree-2-to-3 threshold itself. The exact new multiplier is the Perron endpoint factor n; the interior gives a separate periodic cancellation.
- [Named matching switches and the reference tournament spine](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3): the all-vertical matching is the marked comparison used to give every alternate cycle a sign. One must not substitute an unsigned adjacency count. In the D row the leaf swap splits off modes and explains exactly why its zero eigendirections disappear from the signed strip product.
- [Projective collars, reciprocity and anchor changes](https://github.com/eliottcassidy2000/math/commit/fcb2395559fbe694e7295a2700a6a76f188f401f): the arithmetic sign is carried by the retained path factors rather than the Weyl size or a numerical coincidence with a tournament order. The E rows factor into named low-order readings.
- [Bott/Adams marked grades](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md): exact degree or growth and the exceptional zero heights are separate reads. The affine factor pays one degree of growth; it cannot repair a killed interior period.

This complements the [Moore-graph double-cover ladder](https://github.com/eliottcassidy2000/math/blob/dc3f48b65477da8e101992755e453878901f28ad/research/koizumi-signed-domino-moore-double-cover-ladder.md): C5's bipartite double cover is the cycle C10 row, while the other Moore covers lie outside the affine classification.
