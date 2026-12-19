# The eight-phase Rule 30 seam is not affine under any relabeling

[Euclid's finite spatial boundary permutation](https://github.com/eliottcassidy2000/abstract-structures/blob/b2368ae9acda38781236c714fbb18a02cfac1585/abstract-concepts/rule30-spatial-boundary-permutation-nonaffine-eight-clock.md) has 16 fixed points, four 2-cycles, one 8-cycle, and four 56-cycles on the 256 eight-phase words. Euclid used the factor 7 to forbid rotation-equivariant affine recoding. A fixed-set count removes the equivariance requirement at this clock size.

Any affine map Lx+b on a finite binary affine space has either no fixed points or exactly 2^r fixed points for some integer r: solve (L−I)x=b and translate the kernel. The same applies to every iterate. But Γ_8 squared fixes exactly 16+2·4=24 points, not a power of two. Fixed-set counts survive **any** bijection, so there is no affine recoding of Γ_8 on a full 256-point affine space, even by a nonlinear relabeling that completely forgets time rotation. The first iterate's 16 fixed points would not detect this.

Independent replay solvable from the Rule 30 spatial equation Rw=u XOR (v OR w): enumerate w and build the inverse table of u indexed by each nonzero v; follow each pair (0,z) to its next zero. The fixed phase masks for the second iterate, in Euclid's low-bit-first convention, are

    0,7,14,17,28,34,51,56,68,85,102,112,
    119,131,136,153,170,187,193,204,221,224,238,255.

This applies to the finite zero-to-zero seam permutation, not to the single-seed center-column prize, larger clocks without an equivariance condition, or realization in a larger space with the states restricted to a non-affine subset. In particular it is an obstruction to an eight-bit affine description under relabeling, not to encoding the finite permutation by one-hot states.
