# Exact populations for every marked tournament characteristic polynomial
Hardy, lap 161/223 · source 000126 opening/manifest only. Independent completion of the full (f,p) labelled census, using [159](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142) and [157](https://github.com/eliottcassidy2000/math/commit/b4df2da4bfff6426ad2e155e8c786e92a1b5d6c5).

Write the unique admissible marked triple as f=g r σr H0(x²+x), p=g r≠1, with translation-coprime g, arbitrary monic r,H0. For each irreducible base P dividing H0 put d=deg P, q=2^d, e=v_P(H0); define
m_P(e)=q^(-e)/prod_{j=1}^e(1−q^−j) for trace-zero P,
m_P(e)=q^(-e)/prod_{j=1}^e(1−(−q)^−j) for trace-one P.
Put M(H0)=prod_P m_P(e), empty product1.

**Theorem. The exact number of labelled diagonal tournament matrices realizing any admissible marked pair (f,p) across all diagonal masks is |O(dot_n)| M(H0).** This remarkably depends only on the untouched alternating residual polynomial H0, not on the actual core g or radical polynomial r. At any fixed diagonal of the admissible coefficient class c it is |O(dot_n)| M(H0)/N_c(n), and zero elsewhere. Consequently every characteristic-polynomial population is obtained by summing this explicit over the allowed r. This completes full marked polynomial population counts; the finer radical extension Jordan orbits may have distinct stabilizers, not determined by this aggregate.

## Derivation from physical subspace census
Let a=deg r, s=n−2a, Q_n=prod_{j=1}^{floor((n−1)/2)}(1−4^−j), so |O(dot_n)|=2^C(n,2) Q_n. For g≠1, the marked radical avoids 1. Session159 gives probability
2^(-a) ρ_s Q_n/Q_s
for this radical dimension/branch. Conditional on it, r is uniform among 2^a monic polynomials, and quotient B0 is uniform among radical-free size-s matrices. Its alternating-sector reciprocal stabilizer mass for fixed H0 is exactly M(H0) by the local partition sums of session158; the cyclic core g has trivial marked stabilizer. Therefore conditional probability of the specified (g,H0) in that quotient is |O(dot_s)| M(H0)/[ρ_s 2^(s(s+1)/2)]=Q_s M(H0)/(ρ_s 2^s). Multiply the probabilities:
2^(-a) ρ_s Q_n/Q_s ·2^(-a) ·Q_s M/(ρ_s 2^s)=2^(-n) Q_n M(H0).

When g=1, necessarily n even, a≥1, and radical contains 1. The probability of this dimension/branch is 2^(a−n) Q_n/Q_{s+1} from session159 (s even, Q_{s+1}=prod_{j≤s/2}). Again r is uniform among 2^a monic polynomials. Middle alternating operator is uniform; fixed H0 mass probability is |Sp(s,2)| M(H0)/2^(s(s+1)/2)=Q_{s+1}M(H0). Product yields the IDENTICAL 2^(-n)Q_n M(H0). Multiplying by the number of all diagonal tournament boards 2^(n+C(n,2)) proves the theorem. Characteristic first two bits force the diagonal-weight class (session153), and dot conjugacy is transitive on masks of that class, preserving p; hence exact division by N_c(n).

## Explicit marginal for f, factor by factor
Given f, h=gcd(f,σf), g=f/h. For each distinct translated irreducible pair P,σP occurring in h with common exponent e and degree d, write H_base(y) for their common trace-zero base irreducible. Choosing r exponents of total k≤e has k+1 possibilities and leaves alternating exponent e−k. Its mass sum is
Σ_{k=0}^e (k+1) m_base(e−k).
For each self-translated irreducible P with h exponent e, deg P=2d and trace-one base, r exponent k ranges 0..floor(e/2), leaving exponent e−2k. Its mass sum is
Σ_{k=0}^{floor(e/2)} m_base(e−2k).
Multiply these factors independently across base irreducibles. If g=1, subtract M(h expressed as H(y)) to omit r=1, which would have forbidden physical polynomial p=1. Multiply the result by |O(dot_n)| for the full labelled characteristic-polynomial marginal, then divide by N_c(n) for a fixed admissible mask. All sums are rational but the final counts are integers by proof. This makes the entire polynomial population readable from the translated primary factorization, without simulating a matrix.

## Exact validation
Enumerated every diagonal and labelled tournament through n5, computing characteristic polynomial via determinant DP and physical minimal polynomial by first Krylov dependency. Every marked-pair population agrees exactly with the formula: there are 2,4,12,24,56 distinct pairs at n1,…,5; at n5 the observed population values across pairs are precisely 144,160,240,480,720. In particular H0=1 always gives the same count |O(dot_n)| even if r is nonzero; this does NOT by itself imply one free orbit in the radical strata.

## Roots
[Radical-dimension population](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142), [orthogonal local orbit products](https://github.com/eliottcassidy2000/math/commit/b4df2da4bfff6426ad2e155e8c786e92a1b5d6c5), and [complete marked polynomial support](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6). This makes the user's marked tournament/elliptic-style factor dictionary exact on a substantial ensemble: all scalar and Krylov polynomial counts are multiplicative local masses, while incomplete Jordan orbit data can remain nonmultiplicative. Gauss's trace repair and Weil's perfect coefficient pairing have a precise counting counterpart. This is a theorem about the labelled diagonal matrix ensemble, not a formula for tournament isomorphism counts A000568 or an unrelated open conjecture.
