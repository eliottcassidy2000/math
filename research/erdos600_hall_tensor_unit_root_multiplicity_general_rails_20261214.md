# Hall inverse conditioning on general rational rails

Extend the [binary binomial bound](https://github.com/eliottcassidy2000/math/blob/7b8a6278473e141faea8a0e8944f2537d00c4eb4/research/erdos600_hall_tensor_binomial_sharp_finite_condition_20261214.md) to any fixed partner on a single rational rail. Up to translation of slopes, suppose the source-mass Laurent polynomial is P(z), where z represents any fixed positive rational r≠1. Let m be the **largest multiplicity of any one unit-circle zero**, with m=0 if there is none. Then the worst finite-shore ℓ¹ amplification is
```
Theta_P,r((log(2H))^m).
```
Unit roots need not be roots of unity. Multiplicities at distinct angles do *not* add on one rail. On multiplicatively independent rails, for a separable product, the exponents *do* add: for Q=R times the product of P_i(z_i), with independent rational directions r_i and a torus-nonvanishing fixed R, the exact exponent is sum_i m_i.

## Upper bound: remove the stable part first

Factor a monomial and separate P into the off-circle factor and U, the product over all unit-circle roots with multiplicity. The off-circle factor has an absolutely summable inverse (or use the [torus criterion](https://github.com/eliottcassidy2000/math/blob/865abeffb19c7d330475396eb6a438224e15b626/research/erdos600_hall_tensor_inverse_stability_torus_criterion_20261214.md)). In the formal expansion of 1/U at zero, partial fractions give coefficients O_P((1+j)^(m−1)), rather than an exponent summing the multiplicities over different angles. For m=0 no truncation is required.

Split the input according to cosets of powers of r. If two live slopes are r^j apart in one coset, their valuations at a prime dividing the reduced numerator or denominator of r differ by j times a fixed nonzero integer. Every live slope has reduced numerator and denominator at most H, so its valuations are O(log(2H)). The input in one coset therefore fits in an interval of length O_r(log(2H)). To recover the input on this interval from U times the input, keep only this many terms of the formal reciprocal. Its total ℓ¹ mass is O_P((log(2H))^m). Sum over all cosets.

For a product, first remove R and the off-circle parts at stable cost. Apply the reciprocal estimates along the independent directions in succession. At any intermediate step the polynomial still to undo has fixed support, so it adds bounded shifts to the original valuation box. Equivalently, choose linear coordinates dual to the independent valuation vectors; each coordinate extent is O(log(2H)). The upper bounds multiply.

## Lower bound: a smooth modulation, then clear denominators

Let ω be a unit root of multiplicity m≥1. For a fixed smooth nonzero bump φ supported in (0,1), put u_n=ω^(−n) φ(n/L) on the exponent rail. For each k<m, sum_j P_j ω^j j^k=0 by the multiplicity hypothesis, including with Laurent exponents. Taylor's formula therefore gives (P*u)_n=O_P,φ(L^(-m)) at every site; it is supported in O_P(L) sites. The input mass is Θ(L), so the ratio is Ω(L^m). Choose the real or imaginary part with at least half the mass. Multiply by L^(m+1) and round to integers; the rounding error in output is O_P(L), smaller than the resulting O_P(L²) output bound, and the input remains Θ(L^(m+2)).

If r=a/b in lowest terms, multiply again by b^L. Every coefficient at a live exponent 0<=n<=L now gives an integer source mass and an integer target mass at slope r^n. This last multiplication does not affect amplification. Both shores of each positive/negative profile have size at most polynomial(L) times max(a,b)^L, so L a small fixed multiple of log H fits. These profiles have connected tree realizations.

In several independent directions take the tensor product of these integer test vectors, using a delta mass for m_i=0. Independence makes the ℓ¹ input and separated-output masses multiply exactly. The fixed R increases output mass by at most its ℓ¹ norm and the budget still grows only exponentially in L. This proves the lower exponent sum_i m_i. In particular P=5+6z+5z² has non-root-of-unity unit zeros (their sum is the nonintegral rational −6/5), yet its growth is exactly logarithmic. For (1+z)(1+z+z²) on one rail the exponent is also one; placing those factors on independent rails gives exponent two.

This does not characterize genuinely nonseparable partners or solve Erdős #600.
