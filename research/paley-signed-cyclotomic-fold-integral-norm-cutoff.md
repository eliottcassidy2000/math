# A signed Paley fold closes the integral norm gap for every input

[Euler's exact rational cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/f2a83a2713125c1e0d46922d5601c3be44b3ed57/research/quaternion-rational-height-floor-local-prime-cutoff.md) leaves open whether the optimum coefficient at the first admissible rung needs denominators. [His Mersenne-prime construction](https://github.com/eliottcassidy2000/abstract-structures/blob/04b5e7ee6825a47e82f6b18df94257d9de544feb/research/mersenne-paley-negacyclic-integral-height-floor.md) solves the no-fold case. The odd part of the projective length can always be folded out, with its sign retained.

**Theorem.** For s≥2 and a positive integer B, the following are equivalent:
1. B=c conj(c) for a coefficient c in Q(ζ_(2^s)).
2. Every prime p≡−1 mod 2^s has even exponent in B.
3. There is such c in **Z[ζ_(2^s)]**.

In particular the first integral height-floor rung and the first rational rung coincide for every Mersenne input, including composite inputs. At quaternion rungs s≥3 it is max(3,1+max v₂(p+1)), taking the inner maximum over odd primes appearing to odd valuation.

## A primitive generator makes the sign work for every odd prime

Let q be any odd prime power, N=q+1, and let λ be a primitive generator of F_(q²)^×, not just an element of order 2N. The projective lines of the two-dimensional F_q-space F_(q²) have representatives λ^j, 0≤j<N. The element λ^N generates F_q^×, so its quadratic character is −1, even when −1 itself is a square. Let

    a_j = chi(det(1,λ^j)),      a_(j+N)=−a_j.

Here det uses any fixed ordered F_q-basis. Multiplication by λ has determinant λ^N, hence the determinant-character matrix on the line representatives has entries (−1)^i a_(j−i). This is the marked negacyclic version of [Paley's orthogonal construction](https://doi.org/10.1002/sapm1933121311).

Each row has q entries ±1 and one zero. Two distinct rows have inner product zero: their determinant linear forms are independent, the product of their values has well-defined quadratic character on a line, and in coordinates given by those forms the sum is Σ_z chi(z)=0. Row signs therefore do not affect orthogonality. Equivalently, in the ring with X^N=−1 the polynomial a(X)=Σ_j a_j X^j obeys

    a(X) a(X^−1)=q.

This can also be read directly: the coefficients of the product are the negacyclic correlations, with all nonconstant correlations zero.

Put D=2^v₂(N). Since N/D is odd, X^N+1 is divisible by X^D+1. Reduce the identity modulo X^D+1. The actual coefficient fold on each residue j is

    b_j = Σ_h (−1)^h a_(j+hD),   0≤j<D.

It yields an algebraic integer c=b(ζ_(2D)) with c conj(c)=q. No ideal class, unit correction, or denominator is introduced. The signs in the fold are essential: ordinary cyclic aggregation imposes X^D=+1 and does not respect X^N=−1.

## From primes to the whole cutoff

For an odd prime p with 2^s not dividing p+1, the constructed 2D-th root has order at most 2^s, so its coefficient embeds in the required ring. For p with even exponent, use a scalar integer supplying the square. For the prime two use norm(1+i)=2. Multiply these witnesses in one cyclotomic frame.

For necessity, when p≡−1 mod 2^s, its Frobenius is the conjugation element. It splits completely in the fixed real subfield and is unramified and inert in the quadratic relative extension at each prime above it. The valuation of a relative norm is even there; the valuation of the rational number B at such a prime equals v_p(B). This excludes odd exponent even with rational denominators. No local-global norm theorem is needed for sufficiency after the signed construction.

For example 511=7·73 attains height √511 already at ζ₁₆: the norm-seven packet embeds there, and 73 is the norm of 8+3i. At norm 31 this gives the first integral rung ζ₆₄. Folding was checked directly for q=3,5,7,11,13,17,19,23,31,41,47,73,97; in particular the cases q≡1 mod 4 need the primitive generator's nonsquare multiplier, not a sign based on chi(−1).

## Archive transfers and scope

- [Paley row to cyclic necklace banks](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/05-knowledge/results/euler_filtration_transport_paley_to_cyclic_necklace_banks_20261212.md): field coordinates need not commute with a cyclic clock. Here changing to projective lines gives an actual negacyclic clock and lets one fold by a ring map rather than average multiplier banks.
- [Golay centroid affine seams](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/05-knowledge/results/lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md): a nonsquare multiplier can flip a sign while preserving the same coarse labels. Here it is exactly what makes the projective wrap antiperiodic.
- [Pisano ramification tower](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/01-canon/theorems/THM-491-lrc-ramification-tower-pisano-signature.md): read the valuation of the actual order datum instead of promoting a generic lift to every rung. Here the exact observable is v₂(p+1), independently verified on each prime factor, not the size of B.

The construction attains the first **height floor** whenever the congruence depth allows it at the chosen rung; it does not compute every higher minimum if the floor fails. Nor does it construct the impossible norm −1 at infinity. The face comparison can preserve the sign in one integral frame, but coherence does not remove that sign obstruction.
