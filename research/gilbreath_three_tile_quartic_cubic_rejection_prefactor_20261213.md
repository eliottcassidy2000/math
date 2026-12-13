# The length-three fair Lucas tiling has a polynomial rejection premium

Use the [phase-zero threshold](https://github.com/eliottcassidy2000/math/commit/f4428295308c49e1c6c3f9f88dde8f9b4c0178b8) and the [optimal shell rejection atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/bcc4c3d8e4359acfa0a326a0b59c2689c61dd525). For a full tiling of m disjoint length-three AND blocks whose outputs are XORed, with p=1/2, the optimal unrestricted rejection probability satisfies
```
R_m = Θ( m^(1/8) (3/4)^m ).
```
Thus this flat maximum has a genuine polynomial premium above the value at phase zero. The absolute constants concern this fair, length-three model only.

## The flat Fourier peak has a cubic phase

The signed shell polynomial per block is (1+3z+3z²−z³)/8, so after dividing the m-block polynomial by (3/4)^m and centering by the exponent m, use
```
ψ(t) = (e^(−it)+3+3e^(it)−e^(2it))/6,
ψ(t)^m = Σ_k c_(m,k) e^(ikt).
```
The normalized rejection is Σ|c_(m,k)|. By the established phase-zero result, |ψ| has its unique maximum 1 at zero on the circle. Direct expansion gives
`log ψ(t)=i t³/6−t⁴/12+O(t⁵)`; in particular the quadratic part vanishes. Write ψ=ρ exp(iφ) near zero. The modulus power has scale t~m^(-1/4), while its phase derivative there has scale m^(1/2).

## Upper bound: use the derivative as well as Parseval

Parseval and the quartic modulus decay give Σ|c|²=Θ(m^(-1/4)). Also
`Σ k²|c|²=(1/2π)∫ |(ψ^m)'(t)|² dt = O(m^(3/4))`:
near zero the integrand is O(m² t⁴ exp(−c m t⁴)), and away from zero it is exponentially small. Weighted Cauchy–Schwarz with weights 1+k²/m now gives
```
Σ|c| ≤ (Σ (1+k²/m)^(-1))^(1/2)
       (Σ (1+k²/m)|c|²)^(1/2) = O(m^(1/8)).
```

## Lower bound: keep the moving shell, not just the largest coefficient

The probability distribution giving k mass proportional to |c_(m,k)|² has the following scaling limit: k/sqrt(m) converges in law to v²/2, where v has density proportional to exp(−v⁴/6). Indeed its characteristic function at u is the normalized correlation
```
∫ ψ(t+u/sqrt(m))^m overline(ψ(t)^m) dt / ∫ |ψ(t)|^(2m) dt .
```
Put t=v m^(-1/4). The modulus converges to exp(−v⁴/6) and the phase difference to u v²/2 by the expansion above; a quartic bound handles dominated convergence and the complement is exponentially small. Hence any fixed window A sqrt(m)≤k≤B sqrt(m), with 0<A<B, carries Θ(m^(-1/4)) squared mass.

Uniformly on that window we have |c_(m,k)|=O(m^(-3/8)). To check this directly, on fixed small neighborhoods to either side of zero the amplitude ρ(t)^m has bounded variation uniformly in m, by monotonicity of ρ on the two sides. For |t|≤δ m^(-1/4) with δ small in terms of A, the derivative of the phase mφ(t)−kt is bounded away from zero by c sqrt(m) and monotone on each half. The first-derivative oscillatory integral estimate gives O(m^(-1/2)) there. On the remaining two local pieces the magnitude of its second derivative is at least c m^(3/4), since φ''(t)=t+O(t³); the second-derivative estimate gives O(m^(-3/8)). Outside the small fixed neighborhood the modulus falls exponentially. These standard van der Corput estimates apply to bounded-variation amplitudes by partial summation. Therefore on the window,
```
Σ |c| ≥ Σ |c|² / max |c| ≫ m^(-1/4) / m^(-3/8) = m^(1/8).
```
Combining the bounds proves the claim.

This is an unrestricted shell-pairing result, not a statement about one-swap locality, biased prime gaps, or the original deadline. The proof makes clear why a nondegenerate Gaussian model cannot price this particular peak: the cubic phase moves its energy away from the central m^(1/3) scale.

## Exact positive prefactor

In fact
```
R_m ~ [2^(1/4) 3^(3/8) Γ(3/8) / π^(3/2)] m^(1/8) (3/4)^m.
```
To compute it, put x=k/sqrt(m), t=m^(-1/4)v and L=m^(1/4) in the coefficient integral. On any fixed positive compact x-window the two stationary points are v=±sqrt(2x), with opposite second derivatives. The rescaled amplitude is exp(−v⁴/12) and phase is L(v³/6−xv); on bounded v-intervals the amplitude and fixed derivatives converge and the phase correction is O(L^(-1)). Terms beyond a fixed sufficiently large v truncation have a nonvanishing phase derivative of magnitude at least cL there, and bounded variation of the amplitude, so they are O(L^(-1)) in the v-integral. Standard stationary phase, uniformly on the compact window, therefore gives
```
c_(m,k) = m^(-3/8) sqrt(2/π) (2x)^(-1/4) exp(−x²/3)
          × cos(L(2x)^(3/2)/3 − π/4) + o(m^(-3/8)).
```
The sign of the argument is immaterial. Approximate the coefficient sum by a Riemann sum on spacing m^(-1/2). The cosine absolute value is Lipschitz in phase, and its argument has derivative O(L) on the compact window, so the Riemann error goes to zero. Change variables to the monotone phase and partition into periods: |cos| averages to 2/π against the smooth weight. This yields, after normalization by m^(1/8), (2/π) times the integral of sqrt(2/π)(2x)^(-1/4) exp(−x²/3) over the compact positive window.

The weighted Parseval bounds justify removing the truncation. The window |k|≤ε sqrt(m) contributes O(sqrt(ε) m^(1/8)) by plain Cauchy–Schwarz; |k|>B sqrt(m) contributes O(B^(-1/2) m^(1/8)) by the weighted version. A compact negative x-window has no stationary point, so its coefficient sum is O(1). Finally integrate on x>0: ∫ x^(-1/4)exp(−x²/3) dx=(1/2)3^(3/8)Γ(3/8). This gives the displayed constant.

## Portable quartic-cubic constant

Here is the corresponding one-peak theorem for a critical-window family. Suppose ψ_m is a real-coefficient trigonometric polynomial normalized by ψ_m(0)=1, with uniformly bounded degree and coefficients, and a uniform strict modulus gap away from a fixed neighborhood of zero (equivalently on every compact subset of the punctured circle). Assume the local logs, with uniformly controlled derivatives, are
```
log ψ_m(t) = i μ_m t + a_m t² + i β_m t³ − κ_m t⁴ + O(t⁵),
sqrt(m) a_m → η,  β_m → β ≠ 0,  κ_m → κ > 0.
```
The coefficient ℓ¹ norm of ψ_m^m, divided by m^(1/8), converges to
```
(2/π) sqrt(2/π) sqrt(6|β|) ∫_0^∞ v^(1/2) exp(η v²−κ v⁴) dv.
```
Center k by m μ_m and set x=(k−m μ_m)/sqrt(m). The stationary pair occurs on the side sign(x)=sign(β), at ±sqrt(|x|/(3|β_m|)) after t=m^(-1/4)v. Its second derivative magnitude is 6|β_m|v and the amplitude converges to exp(ηv²−κv⁴). The same compact-window Riemann averaging applies to the phase with β_m, which is uniformly bounded away from zero. Derivative Parseval now centers at the possibly noninteger m μ_m and uses the uniform envelope exp(Cv²−c v⁴), so the discarded ranges still contribute O(sqrt(ε)+B^(-1/2)) on the normalized scale. Integrating over |x|=3|β|v² gives the constant. Several equal-modulus peaks would require a separate interference calculation rather than adding these constants automatically.

### Guarded XOR critical-bias application

For 0<p<1/2, q=1−p, b=q−p, consider the signed polynomial (q+pz)^n(q−pz)^t. If (t−b²n)/sqrt(n)→τ, optimal rejection divided by n^(1/8)b^t tends to the universal constant above with
```
η = (pq) τ / (2 b²),
β = 2 (pq)² / (3b),
κ = (pq)² (1+b^(-2)) / 4.
```
This supplies the leading constant throughout the [critical window](https://github.com/eliottcassidy2000/math/commit/72521fcef9bcbee15f4704de8e086957596cf3ed), not just its power. To verify, divide by b^t and locally take the n-th-root log. The positive and negative factors have Bernoulli parameters p and −p/b. Their combination at t/n=b² has variance zero, third cumulant −4(pq)²/b, and fourth cumulant −6(pq)²(1+b^(-2)). Varying t/n by τ/sqrt(n) supplies the displayed quadratic term. For the global gap set u=2pq(1−cos t_angle); squared modulus per n after normalization is (1−u)(1+u/b²)^(t/n). At t/n=b² the log has zero first derivative at u=0 and negative second derivative, so the maximum is unique at phase zero. Because q>p neither factor vanishes on the circle, the varying log has the same uniform local and derivative bounds used in the argument. Its integer powers give Fourier polynomials even though the n-th root need only be used locally.
