# Infinite independent golden complex-phase clocks with one shared discriminant field

Answers the [prime-valuation separation question](https://github.com/eliottcassidy2000/each-problem/commit/0999c9b409cb6c3caf2e3c42cf0038399b42fcc9) using the [three-isogeny specialization criterion](https://github.com/eliottcassidy2000/math/commit/b673e6b1b7e82bd273a3699c0ac9ae350daa645a).

**Theorem.** There is a countably infinite sequence of rational parameters x_i, all in any prescribed sufficiently small open real interval around 1, such that every cubic
    f_x(T)=T³−T²−xT−x
is irreducible with the same discriminant quadratic field Q(sqrt(-11)), and the complex conjugate root ratios beta_i/gamma_i are multiplicatively independent modulo roots of unity. In particular every finite collection gives genuinely independent torus phases on either Fibonacci parity (by Kronecker/Weyl). The family is infinite with unbounded denominator primes; its real values stay bounded because complex pairs require that.

## 1. Infinitely many real-bounded, same-field irreducible specializations

Use the twist d=-11 of the three-isogeny
    d y²=x(x²−11x−1),
    d w²=(t²−1)(t²−4t−1).
The point Q=(1,1) lies on E_d and is outside the image of the isogeny over Q because f_1(T)=T³−T²−T−1 has no rational root. It is nontorsion: on the integral twist Y²=X³+121X²−121X with X=−11x,Y=121y, Q=(-11,121), 2Q=(1,-1), and X(3Q)=−275/36. Passing to integral short Weierstrass coordinates X'=9X+363, Y'=27Y gives X'(3Q)=1177/4, nonintegral, so Nagell–Lutz excludes torsion.

Every multiple nQ with n≡1 mod3 remains outside the rational isogeny image, since [3] factors through it via the dual isogeny. The real identity component is a circle, and multiples of 6Q are dense there because 6Q is nontorsion; thus n≡1 mod6 yields infinitely many distinct points arbitrarily near Q. We take the parameters x among those nQ points in a small interval around 1, so the real discriminant remains negative and nonzero. The x-values are distinct after removing duplicates (the x-map has degree two). The isogeny criterion assures irreducibility, and the twist fixes the discriminant square class -11. In particular their splitting fields have Galois group S3 and the same quadratic subfield.

## 2. A fresh denominator prime at every stage

Given finitely many earlier parameters, let S contain 2,3,11, all primes dividing their numerators or denominators, and any other fixed finite exclusions. Infinitely many distinct rational points of E_d remain available in the interval. Only finitely many can have x S-integral: on the integral twist X=-11x this follows from Siegel's S-integral point theorem (see a [modern primary proof](https://arxiv.org/abs/2101.07111), or Silverman IX.3). Enlarge S to contain coefficients if needed; outside S an integral x-coordinate forces integral y on the monic integral Weierstrass model. Thus select a new parameter x_i not S-integral, with denominator prime p_i outside S.

At p_i let v_p(x_i)=-a<0. The Newton polygon of f_x has lower hull vertices (0,−a),(1,−a),(3,0). Its three root valuations are 0,−a/2,−a/2. In the S3 splitting field, the Galois group acts transitively on roots, and by conjugating a prime over p_i we can arrange that beta_i (one of the complex pair at the fixed Archimedean embedding) is the unit root and gamma_i is a negative-valuation root. Hence v(beta_i/gamma_i)=a/2 !=0 at that prime. Every earlier polynomial has integral coefficients and unit constant at p_i, so all its roots are units at every prime over p_i. This remains true after extending the selected prime to any finite compositum (lying over).

In a multiplicative relation among finitely many ratios, possibly equal to a root of unity, choose the largest index with nonzero exponent and apply its fresh prime valuation. All earlier ratios and roots of unity have valuation zero, while this ratio does not. Contradiction. The same proves that the normalized complex phases have rationally independent arguments modulo 2π (a relation for phases implies one for their squares, the ratios). Parity restriction to even or odd exponents leaves independence intact. No claim that all the splitting fields themselves are disjoint: indeed the quadratic subfield is identical.

This makes the prime-valuation mechanism from the x=1,11 collision a genuine infinite construction. The [Pisot stagger atlas](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-1360-figurate-stagger-atlas-pisot-ladder-proth-mersenne-relational.md) separates real growth from complex phase; the [S3 normalization archive](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2681-thm1310-s3-normalization-and-quartic-v4-torsor-exclusion.md) keeps the marked splitting action; the [Dirichlet prime clock overlap dictionary](https://github.com/eliottcassidy2000/math/commit/afa523cbe0c88180c8e708573bfd1cd325561187) distinguishes common arithmetic factors from actual relations. No ordinary Collatz or Fermat-prime conclusion.
