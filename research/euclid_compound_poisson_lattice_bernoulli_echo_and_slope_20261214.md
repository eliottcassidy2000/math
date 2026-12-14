# Lattice echoes: Bernoulli phase through second order, and a slope jump

**Scope.** A bounded positive lattice jump J has maximal span d (J/d is integer-valued with support gcd one). Let Y_t be the sum of a Poisson(t) number of iid copies of J, μ=E J, σ²=E J², and (F(t)=E|Y_t-tμ|/(2tμ)). This is a compound-Poisson **control**, not a claim about Gaussian shot noise, endpoint residues at finite rank, or actual primes.

Input: [Ramanujan's pure-Poisson lattice control](https://github.com/eliottcassidy2000/math/commit/4d784723064a64e468c00d3e56dfb11abf9c28ba), [Lagrange's exact fractional-intensity Poisson expansion](https://github.com/eliottcassidy2000/math/commit/f8536e2eb8a9c2c3e153bd2990e3c91f92026db3), and the [archived Bernoulli boundary jump](https://github.com/eliottcassidy2000/math/blob/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7/05-knowledge/results/bernoulli_boundary_20260925.md). In contrast, the [Gaussian shot-noise expansion](https://github.com/eliottcassidy2000/math/commit/472d1ff4182dfe23ba04f9c7656359233e9fedb0) has no lattice echoes and admits smooth differentiation of its coefficients.

Write θ={tμ/d}, c_r=E J^r/σ^r. Let a=(c₃²−c₄)/24 and b=c₆/240−c₃c₅/48−5c₄²/384+35c₃²c₄/576−35c₃⁴/1152 be the two zero-frequency corrections. Define g=c₄/8−5c₃²/24. Uniformly in the phase of t,
```
F(t)/(σ/(μ√(2πt))) =
  1 + [a − d² B₂(θ)/(2σ²)]/t
    + [b − g d² B₂(θ)/(2σ²) − c₃ d³ B₃(θ)/(6σ³)
          + d⁴ B₄(θ)/(8σ⁴)]/t² + O(t^-3).
```
The Bernoulli polynomials are B₂=z²−z+1/6, B₃=z³−3z²/2+z/2 and B₄=z⁴−2z³+z²−1/30. Thus the first correction from the remote frequencies depends just on the lattice spacing and the fractional location of the mean; the second is where the shape and its orientation start to enter. The pure-Poisson formula follows by taking J=1.

## Fourier peaks and uniform error

For (Z=(Y_t-tμ)/(σ√t)), the normalized characteristic function ψ has exact echoes at (T_m=2πmσ√t/d):
```
ψ(T_m+u)=exp(−2π i m θ) ψ(u).
```
Use E|Z|=(2/π)∫_0^∞(1−Re ψ(u))du/u², separating the zero-frequency band from the cells centered at T_m, m≥1. At zero use the ordinary even cumulant expansion; it gives a,b by Gaussian integration. In every cell, outside |u|≤t^(1/16) the periodic modulus is exponentially small in a positive power of t: within a small fixed fraction of T_1 the exponent is bounded by −c u², and beyond it up to half the period the fixed jump characteristic real part stays bounded away from 1 by maximal span. The denominator in a positive cell is at least (T_m/2)², so the remote errors sum.

For the central part of each positive cell, expand (T_m+u)^−2 and the zero-band characteristic function together. With I=√(2π), the integrated contribution of the echo to ∫ Re(ψ(v))dv/v² is
```
I/T_m² · [(1+g/t+3/T_m²) cos(2πmθ)
              + c₃/(T_m√t) sin(2πmθ) + O(t^-2)].
```
The imaginary cross term comes from multiplying the odd cubic contribution (−i c₃u³)/(6√t) by the odd denominator term −2u/T_m. Every omitted half-order integrates to zero on the symmetric interval: replacing t^−1/2 by its negative is the same as changing u to −u before multiplying by the fixed echo phase. Taylor remainders are dominated by a fixed polynomial times a Gaussian, uniformly in m≥1, since 1/T_m=O(t^−1/2/m). The remainder O(T_m^−2 t^−2) is summable and contributes O(t^−3) to the relative expansion. Summing the cosine m^−2 and m^−4 series and the sine m^−3 series gives B₂, B₄ and B₃ with the displayed signs. Repeating the same expansion gives higher-order phase polynomials without any nonuniform cutoff on the echo index.

## An exact derivative jump invisible to the smooth expansion

Since F(t)=E[(tμ−Y_t)_+]/(tμ), at each t₀>0 with t₀μ in dℤ the derivative jump (right slope minus left slope) is exactly
```
P(Y_(t₀)=t₀μ)/t₀ .
```
Indeed near t₀ only the summand at lattice value t₀μ changes its positive-part branch. Other involved probabilities are smooth in t, and when differentiating the new summand the derivative of its probability is multiplied by zero at t₀. For large such t₀, local Fourier inversion over one period gives P(Y_(t₀)=t₀μ)∼d/(σ√(2πt₀)): on the mean lattice point the centered characteristic's zero-frequency Gaussian contributes that value, and the rest of the fundamental cell is negligible by the same bound as above. Thus the jumps are asymptotic to d/(σ√(2π)t₀^(3/2)), **the same order as the leading smooth derivative**. This matches the jump of the derivative of periodic B₂, since B₂'=2B₁ and B₁ has an endpoint discontinuity. The lattice correction is one order smaller in F itself, but cannot be forgotten when predicting its slope.

As a check, for J=1 the relative first coefficients are −1/12 at an integer and +1/24 at a half-integer, and the second coefficients are 1/288 and 1/1152 respectively. For J uniform on {1,2}, at t=400.625 the phase is 0.9375. Direct probability recursion for the compound Poisson law yields a recovered second coefficient 0.0038486131, versus the formula's 0.0038472583; their difference is consistent with the next order.
