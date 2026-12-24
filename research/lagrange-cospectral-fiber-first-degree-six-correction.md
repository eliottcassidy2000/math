# Degree-six cospectral gap under arbitrary common regular fibers

Take the [nine-vertex cospectral pair](https://github.com/eliottcassidy2000/each-problem/commit/1e7c0d36e663e0cfb8a097fd9f67ca33fb486613) on the same ordered labels, with after-minus-before Δ(6J−C)=−768. Replace each vertex v by any regular t-vertex tournament F_v, using the same fiber at each label in both boards. The fibers need not agree with one another; t is odd. Denote total order N=9t. Then the inflated pair is regular and remains exactly cospectral, and its degree-six difference is
```
ΔW6 = −256 t^5/(9t)_6,
lim_(t→∞) N ΔW6 = −256/9^5.
```
In the mean-normalized Walsh polynomial the coefficient of z^6 therefore has a nonzero relative-order 1/N effect even though the leading determinants agree for the entire family. This is an exact formula at that degree, not the first correction to the full Hamilton count at z=1.

## Proof

Write the inflated skew matrix as A⊗J_t + diag_v F_v. Regularity annihilates all mixed products of these two summands. Equivalently, the block-constant subspace has operator tA; its orthogonal complement carries the direct sum of the restricted F_v. This proves regularity and spectrum equality.

For vertices in distinct fibers i,j, an entry of the first power is A_ij, of the square is t(A²)_ij and of the cube is t²(A³)_ij. There are t² named cross pairs for each ordered base pair. Thus their contributions to J and C are t^5 times the base cross contributions. Within a fiber the cube from the base is zero because a skew cube has zero diagonal; the square from the base is −t·8 on each cell and the first power from the base is zero. Consequently all internal fiber terms in the two inflated boards agree. The diagonal terms in the base C also agree, so the entire Δ(6J−C) scales by t^5. The [exact degree-six formula](https://github.com/eliottcassidy2000/each-problem/commit/1e7c0d36e663e0cfb8a097fd9f67ca33fb486613) now gives the claim, since all trace terms cancel.

The weighted-cycle asymptotics in [Divoux–Wang §5](https://arxiv.org/html/2610.23755v1#S5.Prop1) give the leading determinant, as in the [weighted apex transfer](https://github.com/eliottcassidy2000/each-problem/commit/094cece203a187d1ccad7b2fc812f0a80e62a8e6); equality of leading determinants does not identify the order-1/N difference. A full relative correction would have to control the sum of higher-degree differences at that scale or refine the uniform determinant error.
