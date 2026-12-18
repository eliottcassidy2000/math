# Projectively merged odd-prime triangle erasure weights at small rank

The [ordered bank hierarchy](https://github.com/eliottcassidy2000/math/blob/1b2cfc8b236b1a9a0e53fb8dde612d133f719448/research/split-witt-odd-prime-triangle-generalized-weights-and-second-shell.md) uses all ordered rows. [Shannon's merged second erasure weight](https://github.com/eliottcassidy2000/abstract-structures/blob/a09d2e591d19857f6a7166eb334733201ce0ed8b/abstract-concepts/witt-projective-triangle-second-erasure-weight.md) counts proportional report functionals once. Here is a hierarchy for that merged bank. Let N=p^r, p odd, and let s>=1 satisfy

    N > max(18s+6, 3(s+1)^2).

The least number of erased **projective** reports hiding an s-dimensional subspace of phases modulo linear gauge is

    s(3N−3s)/2                 (p>=5),
    s(3N−3s−4)/2               (p=3).

For p>=5 equality planes are precisely the coordinate subspaces supported on s points S, with no distinct a,b in S whose sum belongs to S. Doubling is allowed. For p=3 equality additionally excludes antipodal pairs, and doubling is excluded by the requirement that no sum a+b (including a=b) lies in S. In particular at N=81 the ternary third weight is 345.

## Exact support identity

For any coordinate subspace on S excluding the origin, of size s, put T=number of ordered a,b in S with a+b in S, J=number of a in S with 2a in S, and A=number of antipodal pairs in S. An ordered report is in the union of all point-register supports precisely when one of its three roles meets S and neither input is zero. Inclusion–exclusion over the roles a,b,a+b gives ordered union size

    U = 3sN−3s²+T−2s.

The last term removes the two kinds of identically zero rows. At p>=5 the number of diagonal rows in the union is 2s−J, so the merged union is (U+2s−J)/2. Thus its excess over the displayed target equals (T−J)/2: only sums of **distinct** points are charged. At p=3 each antipodal projective class touching S contributes four ordered reports instead of two. There are s−A such classes, hence the merged union is U/2−s+A, and its excess equals T/2+A. This calculation needs support, not cancellation for one chosen amplitude vector.

The bounds are realized by sets in an affine hyperplane where one fixed nonzero linear functional equals 1, when r>=2: the size N/p is at least sqrt(N), greater than s under the size hypothesis. Such sets are sum-free and have no antipodes. For r=1 in the permitted range p>=5, {floor(p/3)+1,...,floor(2p/3)} contains at least s points and is sum-free modulo p, because any sum is above the interval before wrapping and below it after wrapping.

## Why every minimum is a coordinate subspace

Represent a basis of the hidden s-dimensional subspace by the coordinates of F:V->F_p^s, F(0)=0. Its erased bank is the support of the vector-valued defect D F after merging. An individual ordered pair is in this support iff at least one basis report fails. If the merged support is no larger than the claimed target, the full ordered support W is bounded by (3s+1)N in both cases: at p>=5, W<=2d; at p=3, W=2d+2K where K<= (N−1)/2 counts antipodal projective classes in the support. Apply the [majority-difference argument](https://github.com/eliottcassidy2000/math/blob/693d2d11a918e4fbb96ce02c0b5467437e2193dc/research/heraclitus-odd-prime-oriented-triangle-register-minimum-distance.md) to this vector directly. The proof uses only equality of differences and works verbatim in the additive group F_p^s. Since W/N²<1/6, it subtracts one linear map and leaves h<(9s+3)/2<N/4 nonzero points. Independence of the s phases requires h>=s.

If h>=s+1 then the exactly-one-role bound W>=3hN−6h² applies to the vector defect. As a function of h this is increasing up to N/4, so W>=3(s+1)N−6(s+1)²>(3s+1)N by the size hypothesis, a contradiction. Therefore h=s. The s nonzero vector values on those s positions necessarily form an invertible coefficient matrix: otherwise a nonzero basis combination would vanish modulo gauge. The subspace is the whole coordinate subspace on S. This permits the exact calculation above and proves all equality cases. Sparse support is unique: two supports of this size differ on at most 2s positions, fewer than the support of a nonzero linear phase.

The improvement over transporting the ordered equality condition is concrete: for p>=5 a set such as {a,2a} can minimize the merged erasure bank even though its ordered union is not minimal. This is a statement about linear information hidden by erasures in a finite bank, not about arithmetic comparison between characteristics.
