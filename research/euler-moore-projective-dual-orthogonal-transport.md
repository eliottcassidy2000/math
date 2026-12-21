# An exact 56-denominator transport between the two projective completions

In the conditional [projective exterior with two marked completions](https://github.com/eliottcassidy2000/math/blob/223e83f9c5a70376b2f218204ba03ca52195588a/research/hadamard-moore-projective-dual-completions-no-polarity.md), let N_P and N_H be the 2850-by-400 incidence matrices of lines against points and planes respectively. Let I_PH be the point-by-plane incidence matrix and J the all-ones matrix of compatible dimensions. The two completions are related by an exact orthogonal matrix
     
    T = (8 I_PH − J)/56
     
from the plane-coordinate space to the point-coordinate space. In fact T is the unique linear transport satisfying N_P T=N_H. This is not a permutation or an isomorphism of the two marked graphs.

For a given line L and plane H the product (N_P I_PH)(L,H) is 8 if L lies in H and 1 otherwise. Thus N_P I_PH=7N_H+J, while N_P J=8J, giving the transport relation directly. For either incidence matrix the column Gram matrix is 56I+J: two distinct points lie on exactly one common line, and the dual statement holds for two planes. They both have full column rank. The formula for T has row and column sums one (each incidence row has 57 ones), so Tᵀ J T=J. Substitution into the Gram identity gives TᵀT=I. If L is the shared exterior adjacency, then diag(I,T) conjugates the full block adjacency of the point completion to that of the plane completion, keeping every exterior coordinate fixed.

The denominator 56 is exact in the individual integral coordinate lattices (nonincident entries are −1/56). The common all-ones vector is unchanged. In the sum-zero integer lattice the denominator is at most seven, because T x=I_PH x/7 there.

On the full coordinate lattice T is integral and invertible away from two and seven. On the sum-zero lattice only seven can carry a defect. These denominators are forced by incidence, not by arbitrarily choosing a map between two equal spectra.

## Exact index of the common sum-zero lattice

The point-plane incidence has rank 85 over F₇, of which 84 directions lie on the sum-zero subspaces. Indeed its columns evaluate 1−ℓ^6 on projective points, as ℓ ranges over the nonzero linear forms modulo scaling. The constant column is in their span because the sum of all columns equals 57 times that column. Powers ℓ^6 span the homogeneous sextics: an annihilating linear functional yields a degree-six polynomial in the four coefficients of ℓ vanishing on F₇⁴. Polynomials of degree at most six in each variable evaluate injectively on that grid, by repeated univariate interpolation, and all sextic multinomial coefficients are units mod 7. Evaluation of sextics on projective points is also injective by homogeneity (and the same grid test). The sextics therefore give 84 independent directions. Each power ℓ^6 has coordinate sum 343=0 mod 7, because 343 projective points are not on its plane; constants have coordinate sum 400=1. Thus the 84 sextic directions are exactly the image of the sum-zero incidence map: the constant direction splits off in both source and target, as verified by the row and column sums.

Consequently for the sum-zero integral lattices W_P and W_H, the group W_H/(W_H ∩ T⁻¹W_P) is (Z/7Z)^84. The dual calculation gives the same index on the point side. This is an exact comparison-register defect; it does not decide ordinary graph isomorphism after forgetting the marked coclique.

## The full coordinate lattice

At the prime two, write T=I_PH/7−J/56. The first term is integral over Z₂; the second is integral on a vector precisely when its coordinate sum is divisible by eight. Thus the full lattice has one cyclic defect of order eight at two. At seven, 400 is a unit, so the constants split off integrally; T is the identity on constants and the sum-zero calculation applies unchanged. Therefore the full integral domain modulo the domain of integrality of T is Z/8Z ⊕ (Z/7Z)^84. The same holds with point and plane exchanged.

## Discriminant pairing of the prime-seven overlap

Work over Z₇ on the sum-zero comparison space. Let U be the point lattice and V the transported plane lattice. Both are self-dual for the dot product (the full coordinate lattice is self-dual, and the constant vector has unit norm 400 at seven). Write L=U∩V. Then L* = U+V by duality of lattice intersections. The two images U/L and V/L in L*/L are complementary isotropic subgroups: each is isotropic by integrality, their intersection is zero, and their sum is everything. Each has dimension 84 over F₇ by the incidence computation above, so the finite discriminant pairing of L is split hyperbolic, with 84 paired directions, and both images are maximal isotropic. In concrete terms the pairing between these images is perfect, so deleting either bank of 84 coordinates discards all of the dual comparison data even though each bank has zero pairing with itself. This is an exact version of keeping both marked charts before contracting an integral overlap.
