# Cyclic 2-adic power roots: primary blocks and determinant sheets

**Status: PROVED** over the integral 2-adic ring, not a count of finite-level matrix roots. The exact finite-level [powering precision law](paley_legendre_power_transport_exact_digit_loss_20261210.md) concerns a fixed characteristic polynomial. This note asks which different characteristic polynomials can occur among integral roots, in any dimension with a cyclic effective reduction.

Let k>=1, s=v2(k), and C in I+2^(s+2) M_n(Z_2). Assume C has an effective expression C=cI+2^h B, h finite, with B mod 2 cyclic. Factor its characteristic polynomial over F_2 as product f_i^e_i of powers of distinct monic irreducibles, and write d_i=e_i deg(f_i), i=1,...,r.

* Among roots A=I mod 2 of A^k=C, odd k has exactly one root. Even k has exactly 2^r roots, one sign per primary block, not one sign per eigenvalue or per dimension.
* With R the unique root in I+4M_n(Z_2), flipping a set of blocks of total dimension D multiplies det R by (-1)^D. Thus both determinant sheets have size 2^(r-1) if any d_i is odd; otherwise all roots have the same determinant. The signed dimension enumerator is the subset polynomial product (1+z^d_i).
* The full characteristic polynomial distinguishes all of the roots, even when their determinants agree. These are exact polynomials, not arbitrary fixed-depth approximations.

## Proof

An integral lift of a cyclic vector for B mod 2 gives a cyclic basis over Z_2. In that basis any matrix commuting with B is determined by its value on the cyclic vector; writing that image in the cyclic basis proves that the commutant is the free algebra O=Z_2[B], free as a Z_2-module of rank n. Commuting with C is equivalent to commuting with B, since 2^h can be cancelled integrally.

For h0>=2, squaring is a bijection 1+2^h0 O onto 1+2^(h0+1) O: the normalized map of coefficients is X -> X+2^(h0-1)X^2, whose inverse is a contraction iteration for each prescribed output. An odd power ell similarly induces X -> ell X + 2^h0 times an integral polynomial in X and is a bijection of 1+2^h0 O. These maps show there is exactly one canonical root R in 1+4O, because C is in 1+2^(s+2)O. The same coefficient argument also proves torsion-freeness of the level-four group: normalized squaring raises the depth by exactly one for nonzero X of minimal depth, and odd powering preserves it.

Any root A commutes with C, hence lies in O, and can be written R J with J=I mod 2 and J^k=1. Since J^2 is in the torsion-free level-four group, J^2=1. An odd k forces J=1. For even k the possibilities are J=I-2P for idempotents P in O, because the involution equation is 4(P^2-P)=0. The reduction O/2O is the product of F_2[X]/(f_i^e_i), with one local factor per i. Each local factor has only its two trivial idempotents. Every idempotent lifts uniquely to O: at each precision the correction is governed by the unit 2P-1 in the equation X^2-X=0. This gives the independent sign choices. The corresponding projectors split the free module into primary summands of ranks d_i (reduce the direct-sum decomposition mod 2 to see their ranks). Determinant multiplication by (-1)^D follows.

For the last claim, work with eigenvalues in an algebraic closure of Q_2. Each eigenvalue lambda of a root A recovers its block from the residue of (lambda^k-c)/2^h: this belongs to exactly one of the distinct irreducible types f_i. Within that block, lambda is an eigenvalue of R or its negative, according to the chosen sign. Eigenvalues of R are 1 mod 4 in the integral closure since R=I+4X with X integral. Their negatives are -1 mod 4, a disjoint class. Thus the multiset of eigenvalues records the sign of every block.

## Controls

* Take B with companion blocks for X, X+1, X^2+X+1, using integral lifts, and C=(I+4B)^2. Its effective reduction is B mod 2 since (C-I)/8=B+2B^2. The block dimensions are (1,1,2): there are eight square roots congruent to I mod 2, four of each determinant.
* Replace the two linear blocks with companion blocks for X^2 and (X+1)^2 and omit the irreducible quadratic block. Reduction remains cyclic, but the dimensions are (2,2), so there are four roots, all with the canonical determinant. Repeated factors contribute block dimension but no additional signs.

The primary decomposition is the necessary marked information. Rank, total dimension and determinant alone do not recover it. Without cyclicity of the effective reduction the integral commutant may be noncommutative, and the finite-sheet count here is not asserted.
