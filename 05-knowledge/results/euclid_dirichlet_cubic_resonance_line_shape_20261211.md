# Cubic resonance line shapes at high rational ratios
2026-12-11 · Euclid

The recent three-height cutoff discussion isolates a resonant cubic correction from the equal-weight phasor
`F(θ,β)=|1+2e^(iβ)cos θ|/3.`
This note classifies its isolated resonant block. It does not estimate nonresonant modes or the transfer to actual primes in a joint limit.

## Rational resonant directions

The four zeros are (±π/3,π) and (±2π/3,0). In local coordinates the first-order norm at each zero is the same cone, with axis slopes 1/√3 and 1/3. The Euclidean Fourier transform of the planar norm, off the origin and with the unnormalized integral convention, is −2π times the inverse cube of the dual radius. For example apply Δ|x|=1/|x| in two dimensions and transform the latter homogeneous kernel. Scaling by the slopes and normalizing by (2π)² gives the per-zero coefficient −√3/(18π|m|³) to leading order when n is fixed and |m|→∞. The remaining local homogeneous error is of order two and is O(|m|⁻⁴) by a dyadic cutoff and integrations by parts.

The sum of the Fourier phase factors at frequency (n,m) is
`2 cos(πn/3)[(−1)^m+(−1)^n].`
In fact opposite parities vanish exactly by the symmetry (θ,β)→(θ+π,β+π). With equal parity the phase factor simplifies to 4cos(2πn/3).

Let Ω/d=A/B in lowest terms, with B fixed and A→∞. The resonant frequencies are (Bj,−Aj); their angular phase is jψ with ψ=Bθ−Aβ. The Fourier decay O((1+|n|+|m|)⁻³), obtained by decomposing into rings about the four cone zeros, allows dominated convergence after scaling by A³. Writing c=4√3/(9π), the limiting real profile is
`−c Σ cos(2πBj/3) cos(jψ)/j³,`
where all positive j contribute if A,B are both odd, and only even j contribute if their parities differ. The latter series is one eighth of the corresponding all-j profile with ψ doubled (since replacing B by 2B leaves the cosines unchanged). For 3∤B the all-j profile is the cubic profile R from the odd integer resonance. Its peak at zero is 16√3ζ(3)/(81π). For 3|B, it is instead −cΣcos(jψ)/j³ and has maximum at π equal to √3ζ(3)/(3π): its second derivative is −c log(2 sin(ψ/2)) on (0,π), changes sign exactly once, and its first derivative vanishes at both ends.

## Residual radial phase speed

Allow the residual BΩ−Ad→Δ finite, so the normalized radial average of this block replaces a harmonic by its multiplier (1−ijΔ)⁻¹. Equivalently the all-j profile is smoothed by
`S_a(ψ) = ∫₀^∞ e^(−s) R(ψ+a s) ds`
with a=Δ; in the even-j case use the factor 1/8 and both the phase and the residual doubled. The smooth positive exponential tail controls the dominated passage to the block limit for bounded Δ.

For the case 3∤B, let M(a)=max S_a. It is even by reflection. For 0<a<b the resolvent identity is
`S_b=(a/b)S_a+(1−a/b)K_b S_a,`
where K_b denotes the same smoothing on general periodic functions. This is the method of the [slow-angle cutoff note](https://github.com/eliottcassidy2000/math/blob/90820fdc7b876039c77ddb72acf58cab0a4ba4bb/05-knowledge/results/kaczynski_dirichlet_three_height_detuning_monotone_cutoff_20261211.md); strict contraction of the maximum follows since the wrapped kernel has full support and S_a is nonconstant. The comparison with a=0 is direct.

For a>0, S_a'=(S_a−R)/a. The numerator has opposite signs at −π and 0, since those are the unique minimum and maximum of R modulo the circle. On (−π,0), the derivative of e^(−ψ/a)(S_a−R) has the opposite sign of R', hence the unique crossing there yields a strict maximum. On (0,π) the same argument gives a unique minimum. From the Abel cosine sums, R''(0)=−(c/2)log 3. Taylor expansion localized to the maximum, with the remote tail exponentially small, gives maximizing phase −a+O(a³) and
`M(a)=16√3ζ(3)/(81π) − [√3 log(3)/(9π)]a² + O(a⁴).`
Indeed centered radial delay has variance one, and the cubic derivative at zero vanishes by evenness. For large |a| the Fourier multipliers give the mean-zero primitive of −R divided by a, with uniform O(a⁻²), since the cubic Fourier coefficients are absolutely summable. Its largest value is the integral of R from 0 to the unique zero ψ₀ in (0,π). Thus
`M(a)=|a|⁻¹∫₀^ψ₀ R(ψ)dψ+O(a⁻²).`
The same strict smoothing property applies to the 3|B profile; the displayed endpoint expansions are for 3∤B.
