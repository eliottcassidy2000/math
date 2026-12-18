# Direct Dedekind and Artin conductor tests: center by the main term, not by another spectrum

Euler's [relative Dedekind test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2ce6cd447b9edd7c70da6065ad98192a8119751b/sources/integer-valued-triangle-dedekind-relative-conductor-grh.md) needs the rational RH sign to protect its comparison from a second spectrum. There is a single-field version with integer comparisons and no separate rational RH assumption. For a meromorphic Artin factor there is a second, genuinely different test: after locating its divisor, test the sign of the signed multiplicities on the critical line. The two tests distinguish the holomorphy problem from the zero-location problem.

## One Dedekind inequality without subtracting ζ

For a number field K let D=|disc K|. At each prime-ideal norm v=N𝔭 place a jump log v at degree d_e(v)=v^(e−1)[1+e(v−1)], and let B_K(x)=sum_(𝔭,e) (x−d_e(v))_+ log v. This reuses the degree clock at norms, not a claim that B_K counts maximal polynomial conductors over K. Let U_Q(x)=sum_p (x−d₂(p))_+ log p be the positive rational second rail; U_Q(x)~2x^(3/2)/(3√2) unconditionally. Take K₀=ceil(12(log D+10)). On any increasing grid of O(x^α log^A x) gaps, α<1, Dedekind GRH for ζ_K is equivalent to

    B_K(x) − x²/2 + K₀ U_Q(x) ≥ 0

eventually on the grid. On integer samples d one may replace x²/2 by floor(d²/(2 log 2))·log 2; all sides then compare actual integer products of prime powers. Rounding differs by <log 2 and is immaterial to both directions. In particular a single comparison at rational prime m-th powers suffices for any fixed m.

The transform in Re(s)>1/2 has protected part D_K(s)/[s(s+1)]−1/[2(s−1)], where D_K=−ζ'_K/ζ_K. This subtracts only the principal pole, not ζ's zeros. Other real poles in this band have strictly negative residue. Delayed prime-ideal powers and U_Q have transforms holomorphic there. Starting with β=1, a bound β on zero real parts gives derivative O_K(x^β(log x)^C) for the main-term-subtracted integrated function, by the truncated [prime-ideal explicit formula](https://sites.unimi.it/molteni/research/papers-pdf/33-molteni-Explicit_versions_of_the_prime_ideal_theorem_for_Dedekind_zeta_functions_under_GRH.pdf) and the O_K(√x) loss of the delayed terms. Interpolate from the preceding sample with this derivative bound. The resulting positive correction has transform holomorphic to the right of γ=max(1/2,β+α−1). Landau forces a real singularity if there is any pole farther right, but the negative real residue would make the transform of the nonnegative tail tend to −∞. Thus there is no such pole. Repeat to reach the critical line. This is the same finite feedback as the [one-sided Dirichlet criterion](https://github.com/eliottcassidy2000/math/blob/44dc6f2db907e6a5b42ddb4c21c6b8aceeb2cd4a/research/integer-valued-triangle-one-sided-dirichlet-grh-conductor.md).

For sufficiency, let Ξ_K(s)=s(s−1)D^(s/2)Γ_R(s)^r₁ Γ_C(s)^r₂ ζ_K(s), with the usual real and complex gamma factors. By the symmetric Hadamard product,

    sum_ρ Re[1/(2−ρ)] = Ξ'_K(2)/Ξ_K(2) ≤ 3/2 + (log D)/2.

The gamma logarithmic derivatives at 2 are negative and so is ζ'_K/ζ_K(2). Under GRH the sum of |1/[ρ(ρ+1)]| is bounded by six times this sum, hence by 9+3 log D. The prime-ideal theorem applied to the second layer gives an integrated delay asymptotic to a x^(3/2), with a=(2/3)(1−1/√2); terms with e≥3 are o(x^(3/2)). Thus the fixed K₀ above supplies a strict margin. No Dedekind divisibility theorem or Artin holomorphy is invoked.

## Two-part criterion for a nontrivial irreducible Artin factor

Let ρ:Gal(F/Q)→GL(V) be nontrivial irreducible, and put a_(p,e)=tr(Frob_p^e on V^I_p), using inertia invariants also at ramified primes. Define B_ρ(x)=sum_(p,e) a_(p,e) log(p)(x−d_e(p))_+. As classical [Brauer meromorphy and the completed functional equation](https://doi.org/10.1023/A:1022695505997) supply, L(s,ρ) is meromorphic, a finite ratio of Hecke L-functions; no Artin holomorphy is presumed. It has no zero or pole at 1 (Brauer reciprocity gives trivial-character multiplicity zero, with the nonprincipal Hecke factors nonzero there). Its completion is correspondingly regular and nonzero at 0.

Artin holomorphy **and** GRH for this factor are equivalent to both tests below:

1. **Locate the divisor.** |B_ρ(x)|=O_ρ(x^(3/2)) on any one of the fixed sublinear-power grids. An eventual two-sided bound in each real and imaginary part is equivalent here.
2. **Read multiplicity signs.** Put
   B̃_ρ(x)=B_ρ(x)+sum_p a_(p,2) log(p)[(x−p²)_+−(x−d₂(p))_+],
   and F(t)=−exp(−3t/2) B̃_ρ(exp(t)). For every real ω require
```
   lim_(T→∞) Re [ ((1/2+iω)(3/2+iω)/T)
                  · integral_0^T F(t) exp(−iωt) dt ] ≥ 0.
```
   The limit exists after Test 1. A single central pole is sufficient to fail Test 2.

For Test 1, the transform of B_ρ differs from (−L'/L)(s)/[s(s+1)] only by a holomorphic function on Re(s)>1/2, so it protects **net** zeros and poles (canceled Brauer factors are not part of the divisor). The sparse bootstrap works with absolute value rather than Landau: starting at β=1, the finite signed combination of truncated Hecke explicit formulas yields the O_ρ(x^β(log x)^C) derivative bound when the *net divisor* has no points right of β. Use the same truncation height for the finite list of Hecke factors before canceling multiplicities. Delay O_ρ(√x) in that derivative is harmless. The sampled absolute bound and the improved derivative imply holomorphy of the Mellin transform right of max(1/2,β+α−1), hence no divisor there. Iterate and reflect. Conversely if the net divisor is supported on the line, the first Riesz mean (sum the finite Hecke formulas before reading the signs) gives the bound even when some multiplicities are negative.

For Test 2, the exact e=2 correction restores the ordinary quadratic prime layer. All delayed e≥3 terms combined are O_ρ(x^(4/3)log x) in the integrated sum (|a_(p,e)|≤dim ρ). No Frobenius-consistency assumption or unproved character-by-character Chebotarev estimate is needed to know the square-root offset. After Test 1 the Riesz formula consequently gives

    F(t)=sum_γ m_γ exp(iγt)/[(1/2+iγ)(3/2+iγ)] + o(1),

where m_γ is the signed order of L(s,ρ) at 1/2+iγ (positive for a zero, negative for a pole). The series is absolutely and uniformly convergent by the finite Brauer zero counts. Individual Bohr means isolate m_ω after multiplying by the stated scalar. Hence the second test is exactly the assertion of no remaining central poles. Outside the critical strip holomorphy follows from the functional equation and the nonvanishing Euler product on the right; on its boundary the Hecke factors have no nontrivial divisor except the already-canceled order at 1 and the usual gamma-imposed zero orders at 0. Thus the two tests imply Artin holomorphy and GRH, and their necessity is immediate from the same formulas. These are reformulations, not unconditional assertions of the test inequalities.

### Equivalent real-part test after locating the divisor

Once Test 1 passes, one can instead require Re(Λ'_ρ/Λ_ρ)(σ+iy)≥0 for all rational σ>1/2 and rational y, where Λ_ρ is the completed factor. The signed Hadamard expansion and reflection in the critical line give

    Re(Λ'_ρ/Λ_ρ)(σ+iy)
       = sum_γ m_γ (σ−1/2)/[(σ−1/2)²+(y−γ)²].

To see the constant cancellation, subtract the log derivative at one regular point of the critical line; the functional equation makes its real part zero, and the log-derivative difference cancels the entire-factor linear constant. Termwise real parts then give the formula with absolute convergence. If all m_γ≥0 the right side is nonnegative. A negative atom instead gives a negative unbounded value approaching its location directly from the right, while the other terms stay bounded there. Density of rational test points makes the stated countable test equivalent. Squaring or autocorrelating the long-time response would not work: it detects |m_γ|² and erases the distinction between a zero and a pole.

## Archive transfers

- [One height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md): subtract the principal main term in the same degree frame, not a full rational spectrum whose zeros could collide with the marked one.
- [Hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): location and signed divisor are two different reports. An unsigned Gram or pair read does not see the distinction between a central zero and a central pole.
- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): correct only the square layer sitting at the critical scale. The higher layers are small enough that they do not change any Bohr multiplier. A named Fourier read rather than a pooled moment retains the sign.

These tests use the polynomial conductor clock to compare genuine Euler coefficients. They do not establish general Artin holomorphy, GRH, or a category of absolute shtukas.
