# Binary Smith loss has an affine tail beyond the last active scale

The [all-odd-side-prime conductor recursion](https://github.com/eliottcassidy2000/math/blob/b31dfa97a62524ddd5e38c3509e6fbf8170d7446/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) does not cover the wild prime two on an even side with an odd factor. Here the only live tame modes are the primitive cube roots. At fixed stack depth, once the side is thick enough, every positive Smith exponent increases by exactly one per added binary level. No other slots begin paying.

Write N=2^r n, n odd, and consider m≥1 scales of F(z)=3+z+z^(-1). Extend Z₂ unramifiedly to split the n-th roots. If 3 does not divide n there is no 2-primary loss. Otherwise the only live blocks are the two primitive cube roots ζ, each with cyclic variable x satisfying x^(2^r)=1. They have identical lists by inversion.

Suppose r≥m. For j=0,…,m−1 the scalar F(ζ^(2^j)x^(2^j)) is a unit times x^(2^j)−ρ_j, with ρ_j≡1 mod 2 and v₂(ρ_j−1)=1. Indeed the reduced golden quadratic has the two simple roots ζ,ζ^(-1). Only the corresponding root factor is nonunit in this tame block. Its distance from ζ has valuation one since F(ζ)=2 and the derivative there is a unit. Put y=x−1. The local polynomial
```
P(y)=∏_(j=0)^(m−1) ((1+y)^(2^j)−ρ_j)
```
is monic of degree v=2^m−1, reduces to y^v, and has all roots of valuation at least η=2^(1−m): each individual shifted factor is Eisenstein. The live block cokernel is the presentation by multiplication by f_r=(1+y)^(2^r)−1 on the free rank-v ring R[y]/P. All v slots are positive there, since f_r reduces to zero. The original block has another 2^r−v zero exponents from padding.

For r≥m+1 factor f_r=f_(r−1) ((1+y)^(2^(r−1))+1). The second factor is 2 times a unit in R[y]/P. To prove this, use the coefficient bound from the odd-prime conductor proof: reduction of y^k into basis degree l has valuation at least η(k−l), by the elementary symmetric coefficients and induction. The leading monomial here has k=2^(r−1)≥2^m>v. Its remainder therefore has all coefficients divisible by two and its constant coefficient divisible by four, since η k≥2. All middle binomial coefficients are already even; their monomials have constant coefficient zero mod two after reduction. The quotient by two therefore has constant term one mod two and is a unit.

Consequently, for r≥m the positive slots of each live block are exactly those at r=m **plus r−m slotwise**. If instead the stack keeps growing past m=r, every extra wrapped scale is exactly 2 on these tame blocks, and its contribution raises **all** 2^r slots there by one. This isolates the remaining genuinely new calculation to the square boundary r=m. It does not use an integral Fourier diagonalization at the wild prime.

Example at r=m=3: modular elimination on side 24 yields positive exponents 2 six times, 3 twice, 4 twice, 5 twice and 7 twice. At r=4,m=3 the side-48 replay yields exactly the predicted shift: 3 six times, 4 twice, 5 twice, 6 twice and 8 twice. The other blocks contribute only zeros. These are exact local convolution statements and do not give an integer-height estimate for Gilbreath.
