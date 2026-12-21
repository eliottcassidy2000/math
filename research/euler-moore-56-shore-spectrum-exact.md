# The 56-shore pin dimension is exactly 1,617

In the [1,806-tie certificate](https://github.com/eliottcassidy2000/math/blob/7463e02a4359d2c6d39b7005ae9b65e7685d3563/research/hadamard-moore-depth-six-spectral-redundant-pins-1805.md), retain the leaf set H in 56 branches and omit the root, all 57 centers and the 56 leaves of the untouched branch. The complement S has 114 vertices, and its graph is exactly a double star with central edge: each center of that edge has 56 pendant leaves. The omitted induced graph is small enough to obtain the missing-mode count exactly, without optimizing a moment inequality.

The positive eigenprojector Q of the ambient Moore graph satisfies 15Q=A+8I−J/50. The compression to S is 8 on differences within either set of 56 leaves (in the scaled matrix 15Q). The remaining four coordinates split under the symmetry exchanging the two halves. In each sector use the normalized center and normalized leaf-constant coordinates. On the odd sector the scaled matrix is

    [7       sqrt(56)]
    [sqrt(56)     8  ].

On the even sector it is

    [9−2/50          (1−2/50)sqrt(56)]
    [(1−2/50)sqrt(56)       8−112/50 ].

Both determinants are zero and both traces positive, so each has rank one. Thus Q[S] has rank 110+2=112. The rank of the restriction of the full 1,729-dimensional +7 eigenspace to S equals this compression rank (write Q=UUᵀ with orthonormal columns spanning the eigenspace). Therefore exactly 1,617 +7 modes vanish on S and are supported on H. These are precisely the eigenvalue-seven modes of A[H]: in one direction extend by zero and use the positive semidefinite compression of the −8 projector, as in the linked pin proof; in the other direction just restrict the eigen-equation.

This forces equality in the linked fourth-moment inequality for (x+1)²(x+8)². After removing the 55 eigenvalue and the 55 quotient copies of −1, every eigenvalue other than the 1,617 copies of +7 is −1 or −8. The zero trace and total dimension determine the total spectrum of A[H] as

    55^1, 7^1617, (−1)^110, (−8)^1408.

In particular the 1,806-tie proof cannot improve its base pin count by using a tighter moment bound on these same 56 shores. Improvement on this carrier must target the extra 76 erasure-resilient pins or change the cut selection. This result is conditional on existence of a degree-57 Moore graph and does not claim a globally optimal number of ties.
