# A polynomial-size isolation gap from the autocorrelation mesh

[Shannon's norm-isolation argument](https://github.com/eliottcassidy2000/math/blob/79799ac933c10909b6f4552695b7f70b52f2a4b4/research/rule90_common_frobenius_norm_minimizers_uniform_isolation.md) rounds a near-minimizing common rational Frobenius operator to a marked representative in each fiber, then clears its degree-p defect on a denominator-p^p mesh. The quadratic **autocorrelation** mesh suffices instead. On a finite abelian p-clock the norm-minimizer exclusion holds with the explicit polynomial radius
```
 δ_p = 1 / (4(6p+1)p²).
```
This is an isolation bound, not a claim about the exact second norm tier.

## A p-local rational unitary rigidity lemma

Let H be a finite abelian p-group and V∈Z[1/p][H], with V* the inversion of its real coefficients. If V V*=1, then every character value α of V is a root of unity. Indeed α belongs to the corresponding p-power cyclotomic number field, and is integral at all primes other than p. That field has a *unique* prime above p, so complex conjugation preserves its local valuation. Since α times its conjugate is 1, the valuation at p is zero as well. Every complex conjugate of α is a character value and has modulus 1. Kronecker's elementary bounded-powers argument now gives a root of unity: the monic polynomials of the powers have bounded integral coefficients, hence only finitely many are possible.

Two rational unitary operators in this p-local ring that differ must be separated by at least **1** in coefficient ℓ1 norm. At a character that sees the difference, the phase ratio is a nontrivial root of unity ζ. Every conjugate ratio is itself a ratio of evaluations on a character of H. If ζ has order m>1, the real mean of its primitive conjugates is μ(m)/φ(m)≤1/2, so at least one lies at distance ≥1 from 1. Evaluation has norm at most 1 on coefficient ℓ1, proving the separation. This need not be a separation by √3 in the larger unitary class.

The unitary condition alone need not imply the common power equation: on C4, (1+T+T²−T³)/2 is unitary, but its i-value is i and its (−1)-value is 1. Likewise the p-primary hypothesis for the rigidity step cannot be deleted: the 5-local unitary (4+2T+T²−2T³)/5 on C4 has i-value (3+4i)/5, not a root of unity. This example isolates the unique-prime use in the proof.

## Near-section rigidity for any finite p-quotient

Let U be a p-local rational unitary operator, of coefficient norm at most M, and let v be its quotient in H/K. Assume the coefficients of v have denominators dividing q=p^a; quotient evaluation preserves unitarity. Put ε=||U||₁−||v||₁, with 0≤ε≤1. In each nonzero quotient fiber place its signed sum a_i on a largest-magnitude representative and nowhere else; discard zero-sum fibers. Call this section V. The proof of Shannon's rounding estimate applies with q in place of p: both U and v have squared coefficient norm 1, and
```
 Σ_i(T_i²−Σ_(x in fiber i)|U_x|²) ≤ 2ε+ε²,
 T_i=Σ_(x in fiber i)|U_x|.
```
In a nonzero fiber T_i≥1/q, so the outside mass is at most q times that fiber's left summand. The section changes U by at most twice its outside mass there. Zero-sum fibers cost at most ε in total. Consequently ||U−V||₁≤(6q+1)ε.

Now
```
 ||V V*−1||₁ ≤ (||U||₁+||V||₁)||U−V||₁ ≤ 2M(6q+1)ε.
```
Its entries have denominator dividing q², and their sum is zero (the quotient augmentation has square 1). If this defect is nonzero its norm is at least 2/q². Thus if 2M(6q+1)ε<2/q² and (6q+1)ε<1, the section is unitary, and the preceding root-of-unity separation forces **U=V**. No p-th power estimate of the section is used. In particular exactness of the common equation is inherited because the recovered section is U itself.

For a normalized common rational operator, iterating the p-power equation to the exponent of H makes every character value a p-power root of unity. Inverse Fourier then puts its rational coefficients in Z[1/p], as required. For a normalized nonshift within ε of g_p=3−2/p, the known elementary-plane quotient is a norm minimizer whenever ε<2/p. Its coefficient mesh is 1/p, and ||U||₁+||V||₁≤7 for ε≤1. Our explicit δ_p makes 7(6p+1)ε<2/p², so the gap follows, uniformly in rank and exponent of the original clock. The near-section lemma also applies to other known quotient tiers after substituting their mesh. The conclusion is a finite rational rigidity test: positive absolute norm is not a mixed-characteristic height bound and supplies no direct inequality for the Gilbreath wall.
