# Generalized Fermat: a Gaussian split-valuation obstruction

**Scope.** This is an unconditional restricted result for the [generalized Fermat docket](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/2aea2780679007b2e8c006c459d6f8839903fb2d/generalised-flt.md). It does not solve the unrestricted question over Q(i), or classify all number fields with no solutions. Unlike the collinear six-point quotient and its interlacing, the proof does not assume that x+y=z.

## In Q(i), a solution must break conjugation at a split prime

**Theorem.** For any n≥3 and any nonzero solution x^n+y^n=z^n over Q(i), at least one of the ratio ideals (x/z),(y/z) is not invariant under conjugation. Equivalently, for some rational split prime the valuations at its two conjugate primes differ on one of the ratios. No bound on the number or size of primes is assumed.

If a ratio ideal (a) is invariant then a/conj(a) is a Gaussian unit. Solving its four possible equations shows a is a nonzero rational multiple of one of 1, i, 1+i, 1−i. Call the first two axes and the other two diagonals. The condition is preserved by integer powers.

For odd n≥3 the axis/diagonal types persist. A diagonal power has real part R=±2^((n−1)/2)q^n with q∈Q*, and imaginary part ±R. If both powers are on axes, their sum can be 1 only if both are real, reducing to [rational Fermat](https://doi.org/10.2307/2118559). If there is one diagonal power, the axis power must be purely imaginary and the diagonal real part must be 1. If there are two diagonal powers, cancelling the imaginary parts forces either their real parts to cancel (impossible) or both real parts to equal 1/2. Both possibilities R=1 or R=1/2 are impossible: v₂(R) ≡ (n−1)/2 mod n, which is neither 0 nor −1 mod n.

For n=4 the axis powers are positive rational fourth powers and the diagonal powers are −4q⁴. Two diagonal powers cannot sum to 1, and two axis powers are ruled out by rational Fermat. The mixed case gives A⁴=1+4B⁴ with A,B∈Q*. Then 1,2B²,A² are the sides of a rational right triangle with square area B², contradicting Fermat's square-area theorem (also follows directly from [Kihel–Levesque, Theorem 1.7](https://doi.org/10.4153/CMB-2002-028-1), the result on primitive Pythagorean areas; a rational square area stays square on primitive rescaling). Finally every n≥3 has an odd prime divisor or is divisible by 4, and passing to the relevant powers preserves the ideal condition. Only conjugate split primes can witness failure of invariance.

**Variant.** For odd n, the same conclusion holds over every imaginary quadratic K other than Q(sqrt(−3)): Q(i) was covered above; in the other cases the only unit values for a/conj(a) are ±1, so a lies on a real or imaginary axis. An odd power remains on its axis, and the real sum 1 forces both ratios to be rational.

**Next gate.** Any putative Gaussian counterexample has an oriented split valuation, not merely a split prime in its support. The [fixed-support unit equation and exponent-content test](https://github.com/eliottcassidy2000/each-problem/blob/main/generalized-fermat/unit-exponent-content.md) can decide any proposed finite set of oriented primes; the remaining problem is to constrain that set uniformly. The [collinear quotient](https://github.com/eliottcassidy2000/each-problem/blob/main/generalized-fermat/collinear-sextet-quotient.md) imposes a different mark (x+y=z); its Galois-orbit results do not impose uniform valuation support on off-line points.

## CM transfer at odd exponents

Let K/F be CM with F totally real and c its CM involution, and suppose μ(K) has order 2 or 4. If (a) is fixed by c, then a/c(a) is a unit. At every complex embedding σ its modulus is one, since σ(c(a)) is the complex conjugate of σ(a). Kronecker’s theorem gives a/c(a)∈μ(K).

For μ(K)={±1}, any odd-exponent solution with both ratio ideals c-fixed already lies in F in normalized coordinates: each power is fixed or anti-fixed by c, and the sum 1 requires both powers to be fixed (one anti-fixed term cannot cancel; two cannot give 1). Their bases are then fixed because the exponent is odd. This is a descent, not an assertion of Fermat over all totally real fields.

For μ(K)=μ₄, we have K=F(i), and the four rays in the Gaussian proof now have coefficients in F. For odd n≥3 the cases with a diagonal still force a diagonal real part R=1 or R=1/2, where R=±2^((n−1)/2)q^n with q∈F*. At any prime P of F above 2 set e_P=v_P(2) with integer normalization. The respective equations give
```
n v_P(q) = −e_P(n−1)/2   or   n v_P(q) = −e_P(n+1)/2.
```
Both (n−1)/2 and (n+1)/2 are coprime to odd n. Thus a diagonal case forces n to divide **every** dyadic ramification index. If even one dyadic e_P is not divisible by n, any c-fixed-profile solution descends to F. In particular all diagonal odd-prime exponents are bounded by the dyadic ramification indices of the fixed field. This does not use collinearity and says nothing about asymmetric profiles.
