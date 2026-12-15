# Consecutive analytic delays are optimal, and equal-cost replacements have a jet test

The [sparse delayed-bank Smith calculation](https://github.com/eliottcassidy2000/math/blob/15b427c9d92642c308381c5379ef2dda4bdf7a80/research/fermat-sparse-analytic-delay-bank-exact-root-quotient-and-smith-tariff.md) prices s consecutive delays on s marked coefficient clocks x_1,…,x_s (distinct integral p-adic numbers). Consider the full monomial-value register, not just values on a one-parameter analytic curve. At delay τ≥0 the row is (x_j^τ)_j.

**Global optimum.** The first s rows generate the entire integral delay row lattice. Thus no other nonnegative delays, even more of them, improve the uniform precision tariff of the consecutive bank at any digit. For prescribed spacing q>0 and initial delay τ₀, the first s allowed delays are likewise optimal among that progression, with clocks x_j^q and initial column factors x_j^τ₀. If these powered clocks are not distinct, replace s by the number of distinct powered clocks for the row-generation assertion.

**Equal-cost replacement.** For distinct x_j, a bank has exactly the same recovery lattice iff its delay monomials span the quotient
```
F_p[X] / ∏_λ (X−λ)^(m_λ),
```
where m_λ is the number of clock nodes reducing to λ. In particular the matrix of Hasse jets, with a column for each (λ,j), 0≤j<m_λ, must have full rank. Its entry for delay τ is binomial(τ,j)λ^(τ−j) if τ≥j and 0 otherwise, with λ^0=1. This test detects losses caused by the time choices, not merely by coalescing spatial clocks.

## Proof

Let P(X)=∏(X−x_j), monic over Z_p. Remainder division writes each future X^τ as an integral linear combination of 1,X,…,X^(s−1) modulo P. Evaluating at the nodes proves the row-lattice generation. The evaluation map on Z_p[X]/P is injective (the nodes are distinct over Q_p), so the question of whether another bank generates the same lattice is exactly whether its monomials generate this free module. By reduction mod p (or Nakayama) this is the stated quotient rank. The Chinese remainder theorem splits its residue clusters, and reading the coefficient of (X−λ)^j gives the Hasse matrix. For the spaced case use remainder division in X^q at the powered nodes before multiplying by the initial factors. For equal-precision reads every further row is a computable integral combination of the consecutive ones. Hence even a strategy selecting delays based on previous replies cannot beat the bound on the full register in the exact finite-digit model.

## One merged unit cluster: balanced delays are equivalent to no added loss

Suppose all clock residues equal one nonzero λ, and take exactly s distinct delays τ_i. The binomial jet matrix after removing the residue-unit scalings has determinant valuation
```
v_p(∏_(i<j)(τ_j−τ_i)) − v_p(∏_(j=0)^(s−1) j!).
```
Here the right side computes the criterion for being a unit: scale the columns and rows of the Hasse matrix by powers of λ and use the binomial Vandermonde determinant over the integers. If this number is positive the bank incurs extra loss; the formula does not in general give the actual coefficient determinant valuation beyond the mod-p test. Its valuation is zero iff, for every ℓ≥1, the delay counts in the residue classes mod p^ℓ differ by at most one. Indeed pair valuation is the sum over ℓ of the counts of colliding pairs; each level is minimized by distributing counts as evenly as possible. Consecutive integers simultaneously realize all these minima, giving the factorial denominator. Thus nonconsecutive balanced sets lose no precision, and an unbalanced set necessarily loses precision even if the original clock valuation ledger has been held fixed.

Example at p=3 with s=4 and all clock residues one: delays (0,1,2,6) pass, but (0,1,3,6) fail. The former balance counts modulo 3 and are distinct modulo 9; the latter loads the zero class three times.

The [split-affine margin jets](https://github.com/eliottcassidy2000/math/blob/6bf23f41f4cb9df0ec6c9740d1ea8ae1ec53005c/research/witt-split-affine-partial-norm-smith-and-unequal-budgets.md) likewise decouple graded residue tests, the [marked height chart](https://github.com/eliottcassidy2000/math/blob/525f11f41c30474592daa5a37ce8584f90857067/research/marked-global-frame-height-exact-volume-mixed-radix.md) shows why retaining the original coordinates matters, and the [physical bank upgrade rule](https://github.com/eliottcassidy2000/math/blob/875e62a9535e49d00131e4015fd53a9e66f8f0e6/research/berggren-fermat-clock-fixed-offset-minimum-precision-upgrades.md) handles a different problem (unequal digits and wrong replies on a nonlinear sheet). The result here is a uniform common-precision statement about a local linear register, not global shtuka descent.
