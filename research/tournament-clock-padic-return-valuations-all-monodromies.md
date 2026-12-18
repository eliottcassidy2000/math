# Every p-adic clock return has a finite valuation skeleton

The [scalar-power lifting law](./tournament-clock-mixed-precision-logarithmic-return-bank.md) gives all deeper valuations once the monodromy is scalar modulo an odd prime, or modulo 4 at 2. An arbitrary integral determinant-one monodromy reaches such a seed after a bounded extra step, and the earlier returns admit exact separate formulas. Thus the graded return tests can be evaluated without treating long marks as short ones.

Let M∈SL₂(Z_ℓ) and let d be the period of the coordinate line in its action on P¹(F_ℓ). In particular d≤ℓ+1. If d does not divide n, v_ℓ((M^n)₂₁)=0. Otherwise write B=M^d, n=dt and b₀=v_ℓ(B₂₁); B is upper triangular mod ℓ. Infinite valuation has its usual meaning; if B₂₁=0 the line is already fixed over Z_ℓ on every multiple of d.

## Odd primes

Write the diagonal residues of B as a,a⁻¹.
- If a²≠1, let h be the multiplicative order of a² mod ℓ. For h∤t the valuation is b₀. For h|t it is v_ℓ((B^h)₂₁)+v_ℓ(t/h).
- If a²=1 and B is scalar mod ℓ, it is b₀+v_ℓ(t).
- If a²=1 without scalarity, it is b₀ when ℓ∤t and v_ℓ((B^ℓ)₂₁)+v_ℓ(t/ℓ) when ℓ|t.

Indeed Cayley–Hamilton gives (B^t)₂₁=B₂₁ U_(t−1)(tr B/2), where the right factor is an integer polynomial in tr B. Modulo ℓ this factor is (a^t−a^(−t))/(a−a⁻¹) for distinct eigenvalues and t a^(t−1) for repeated eigenvalues. In the distinct case B diagonalizes over F_ℓ and B^h is scalar. In the repeated non-scalar case B^ℓ is scalar by the unipotent binomial. Apply scalar LTE to those seeds. No claim that the seed costs exactly one logarithmic digit is needed.

For instance at ℓ=5, B=[[2,1],[5,3]] has b₀=1, h=2 and seed valuation v₅((B²)₂₁)=2. At ℓ=3, B=[[1,1],[6,7]] is non-scalar unipotent mod 3; b₀=1, but (B³)₂₁=378 has valuation 3, exceeding b₀+1. So dropping the intermediate seed can actually give a wrong precision.

## The prime two

For odd t the valuation is b₀. If v₂(t)=1, the valuation is v₂((B²)₂₁): the odd power of B² has an odd Lucas factor. If 4|t, the valuation is v₂((B⁴)₂₁)+v₂(t/4). Indeed B mod 2 is upper unipotent, so B²≡I mod 2 and B⁴≡I mod 4, after which the scalar lifting law applies. These three cases also work when B is already scalar or a smaller seed is available.

Consequently all precision thresholds in [Hadamard's graded gcd compression](./tournament-clock-integral-mixed-phase-weighted-return-ideal.md) are controlled by the finite set of seed valuations above plus divisibility and v_ℓ of the tested exponents. The actual anchor measurements in the different phases remain necessary; this evaluates the shared return register, not each phase's local anchor.
