# The last dyadic digit has a subfield-sized ambiguity

The [finite irreducible-anchor comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/d5c88e8d8ed3c04eb34b4099f6a8f69583d27a92) leaves the same top-bit commutator with an element of F=𝔽_(2^g) in every reduced period coordinate. It follows that the number of distinct possible top-digit matrices is **exactly 2^(g−d)**, where d|g, and every divisor d occurs already on symmetric pure-uniformizer periods. Thus, for prime rank g, the last digit is either completely fixed or has exactly 2^(g−1) possibilities. A single third linked shift can make d=g, as in the [sharp three-shift result](https://github.com/eliottcassidy2000/math/commit/b941a0c5956025af229fdccc6a8c961f2667a8ab).

## Count the comparisons, not just the directions

Use the two linked anchors I,D with D irreducible mod 2 and n≥2. Their residual congruences modulo 2^n are A=±I+2^(n−1)X for X in the matrix copy of F. The sign is immaterial, and the top-bit change on a reduced coordinate matrix M is XᵀM+MX=[X,M] because each X is symmetric and the characteristic is 2. For a list of coordinate matrices (M_i) in any faithful binary coefficient presentation of the Kummer entries, the same X acts on every coordinate. Coordinates whose Kummer factors have exponent less than 2^n are omitted: the top-bit operator vanishes there. Denote by E the set of X∈F commuting with all the surviving M_i. It is a unital subring of the finite field F: closed under addition, multiplication and inversion of nonzero elements. Hence E=𝔽_(2^d) with d|g. The simultaneous commutator is an 𝔽₂-linear map with kernel E, so its image, and therefore the actual top-bit ambiguity set, has 2^(g−d) elements. In the pure matrix case this directly counts all distinct congruent top-bit answers, not possible comparison matrices with repetitions.

## Every subfield occurs on an actual symmetric period

Identify F with the standard binary bilinear space using the trace construction for D. Thus the dot product is B(x,y)=Tr_(F/𝔽₂)(μxy) for some μ∈F×. Fix the subfield E=𝔽_(2^d) and any v∈F×. Define
```
M(x) = v · Tr_(F/E)(μ v x).
```
This map is E-linear and self-adjoint for B, since
```
B(Mx,y)=Tr_(E/𝔽₂)(Tr_(F/E)(μvx) · Tr_(F/E)(μvy)),
```
which is symmetric in x,y. Its image is exactly Ev, by surjectivity of the field trace pairing. If multiplication by z∈F commutes with M, it preserves Ev, which forces z∈E. Conversely M is E-linear. Thus the commutant of M inside F is exactly E. Lift its symmetric binary matrix to an integral symmetric matrix and add a large even multiple of I to make it positive definite. This produces a legitimate pure-uniformizer period matrix without changing the binary calculation.

For several genuine period coordinates, the stabilizing subfield is the intersection of their individual stabilizing subfields, hence the degree is the gcd of those degrees. This is an explicit information count for the linked experiment; it says nothing about recovering these anchors from unmarked Tate towers or estimating a global height.
