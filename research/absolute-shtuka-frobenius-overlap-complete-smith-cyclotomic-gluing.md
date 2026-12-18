# The complete Frobenius-overlap Smith spectrum via cyclotomic gluing

This settles all tiers of [the marked overlap](./absolute-shtuka-mixed-characteristic-frobenius-sharp-multidigit-radix.md), extending [the first two tiers](./absolute-shtuka-frobenius-overlap-delayed-second-smith-tier.md) and [Hadamard's prime-square calculation](./absolute-shtuka-frobenius-carry-smith-gap-and-prime-square.md). The calculation does not split the cyclotomic lattices rationally and discard the integral seam: each retained seam contributes exactly one extra p on every lower branch.

Let R=Z_p, q=p^a and a>=1. The R-module R[X]/(X^q,(1+X)^q−1) has one free direction and, for j=1,...,a, exponent

    j−1 + (p^j−1)/(p−1)

with multiplicity (p−1)p^(a−j). Examples: at p=3, a=3 the finite list is 18 copies of 1, 6 of 5 and 2 of 15. At p=2, the finite exponents begin 1,4,9,18,35. For precision m simply truncate each exponent at m, including the free one.

## Keep the cyclotomic seam in the lattice

Set N=q−1. For 1≤i≤a define F_i=Φ_(p^i)(1+X), G_i=((1+X)^(p^i)−1)/X, B_i=R[X]/G_i, and O_i=R[X]/F_i. Multiplication by X identifies B_a with the augmentation ideal in R[X]/((1+X)^q−1); quotienting by X^q removes X^N B_a from that ideal. Constants give the free summand. It thus suffices to compute multiplication by X^N on B_a.

For i≥2 write d=p^(i−1), e=(p−1)d, s=d−1, and x for the class of X in O=O_i. The polynomial F_i is Eisenstein: it is monic, mod p it is X^e, and its constant term is p. Thus O is a DVR with v_O(x)=1 and x^e=pU for a unit U in O. Since G_i=F_i G_(i−1), there is the integral fiber product

    B_i = O ×_(F_p[X]/X^s) B_(i−1).

Indeed, F_i equals p modulo G_(i−1): sum the powers of (1+X)^d there, where (1+X)^d=1. In O, G_(i−1) has x-adic valuation s: its leading term x^s has that valuation, and the other coefficients are multiples of p of valuation e>s. Hence the two quotient maps in the fiber product are reduction mod x^s and mod p, in their named X-coordinates. The map from B_i to the fiber product is onto by the elementary two-ideal exact sequence. Its kernel is zero since the monic polynomials F_i and G_(i−1) are coprime over the fraction field and the intersection of their integral ideals is their product by monic division.

## One seam, one extra p

Write N=e t+s with t=(p^(a−i+1)−1)/(p−1), and let L=B_(i−1), with endomorphism M given by multiplication by X^N. We prove by induction that the current layer gives e slots of exponent t and that the remaining matrix is equivalent to pM. For i=1, s=0 and B_1=O_1, so directly there are e=p−1 slots of exponent t. For i≥2 the induction hypothesis gives M divisible by p^(pt+1); since t≥1, pt+1≥t+2.

Choose the R-linear lift J:L→O that sends a representative of degree <s to the same polynomial in x. It reduces to the named residue isomorphism L/p→O/(x^s). Parametrize B_i by (u,v) in O⊕L with actual components (x^s u+Jv,v). Multiplication by X^N takes the form

    (u,v) ↦ (p^t U^t x^s u + p^t U^t Jv − x^(−s) J(Mv), Mv).

The correction x^(−s) J(Mv) is in p^(t+1)O, since Mv∈p^(t+2)L and e>s. Divide the whole map by p^t, then scale the top output by the unit U^(−t). Its top row is now [x^s, T], where T≡J mod pO. The top row is surjective: modulo x^s, T induces the full residue isomorphism. Its kernel projects isomorphically to pL, since Tv∈x^s O exactly for v∈pL, and u is then uniquely determined. Split off the top row using surjectivity over R and use bottom row operations to clear that summand. The surviving map on the kernel is p^(−t)M restricted to pL, i.e. p^(1−t)M in the original L-basis. Restoring the removed p^t gives e slots of exponent t and the lower matrix pM, as asserted.

Iterate from i=a down to i=1. The layer with index j=a−i+1 receives j−1 extra p's from the seams above, and t=(p^j−1)/(p−1) from its own cyclotomic uniformizer. This proves all multiplicities and all exponents at once. The local power balance uses the marked integral fiber product, not the rational eigenvalue list, and supplies no cross-prime height bound.
