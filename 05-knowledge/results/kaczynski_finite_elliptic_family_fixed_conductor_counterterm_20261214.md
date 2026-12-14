# A fixed effective counterterm for a finite family of elliptic curves

[Hadamard's finite-family rational area](https://github.com/eliottcassidy2000/math/blob/5964c1c86a1b12acea4ef40868275f5f84db479a/research/hadamard_gilbreath_finite_elliptic_family_single_rational_rh_sign_20261214.md) uses an integer counterterm exceeding the sum of analytic ranks minus half the family size. [Euler's alternative](https://github.com/eliottcassidy2000/abstract-structures/commit/e3cc897fbcd2848b65798344d3f8cfe6b1bb6121) uses a growing counterterm to avoid knowing ranks. There is a fixed counterterm computable directly from conductors, without even separating CM curves.

For a finite family E_i/Q, 1≤i≤m, with conductors N_i, take

    C = Σ_i (10 + ceil(log₂ N_i)).

At good primes common to the family put w_p=C+Σ_i a_(i,p). Then their RH statements all hold **iff**

    Σ_(p≤n⁴ good) w_p (n⁴−p)/p ≥ 0

for every sufficiently large integer n. No signs are asserted unconditionally.

## A uniform effective bound for each analytic rank

Use arithmetic normalization, center 1, and put Λ_E(s)=N^(s/2)(2π)^(-s)Γ(s)L(E,s). Its completed function is entire of order one and is even or odd about the center. Pair its zeros ±(ρ−1) in the centered Hadamard product. The paired product converges locally after removing the central power, because the zero set has order one and Σ_noncentral |ρ−1|^(-2)<∞. The centered functional equation makes the remaining exponential factor constant after the central power is removed. Logarithmic differentiation at s=2 gives

    r + Σ_noncentral Re[1/(2−ρ)] = Λ_E'(2)/Λ_E(2),

with the sum understood in the centered paired order; the real terms in fact converge absolutely. Every real part is positive because the Euler product is absolutely nonzero for Re ρ>3/2, and the functional equation reflects the other edge. Consequently

    r ≤ (1/2) log N − log(2π) + Γ'(2)/Γ(2) + |L'(E,2)/L(E,2)|
      < (1/2) log N + 10.

For the last bound, Hasse and the standard bad local factors give |L'/L(E,2)|≤2Σ_(n≥2) Λ(n)/n^(3/2)≤2Σ log(n)/n^(3/2)<9. The sum is bounded by the integral 4 plus the maximum of the unimodal function log x/x^(3/2), which is below 1/2. Also Γ'(2)/Γ(2)=1−γ<1. In particular the chosen C is strictly larger than the sum of ranks. The bound uses no RH and involves no search for a first zero.

## The same square bias for CM curves

In place of non-CM Sato–Tate use the diagonal Rankin–Selberg prime number theorem ([Liu–Ye, Theorem 2.3](https://intlpress.com/site/pub/files/_fulltext/journals/pamq/2007/0003/0002/PAMQ-2007-0003-0002-a004.pdf)). The unitary automorphic form attached to any elliptic curve over Q is cuspidal and self-contragredient, including the dihedral CM case. Removing higher powers at good primes gives Σ_(p≤X) (a_p²/p) log p ∼ X. By partial summation, half of the prime-square trace a_p²−2p consequently has the same negative mean producing the 1/2 bias per curve in the area calculation, with or without CM. Under RH one may therefore run Hadamard's proof verbatim after this replacement: the normalized area has leading coefficient C+m/2−Σ r_i>0 times log log X.

For the converse all elliptic logarithmic singularities add with nonnegative zero multiplicities. The C-term is holomorphic strictly right of the center and cannot cancel a zero. The same [quartic chord argument](https://github.com/eliottcassidy2000/math/commit/7ce3607d31d8903cbbfb71365efdff4c1ca447b8) applies since w_p/p=O(p^(−1/2)) for the fixed finite family. It changes a sampled lower bound by at most O(X) in the area; after dividing by X one adds a constant, creating a pole only at the center boundary. Landau's negative-real-logarithm contradiction then excludes off-line zeros of each member. Thus this is one entirely rational fixed-coefficient sign problem for the finite family, not an inference from positivity at finitely many plotted knots.
