# The exact leading constant across the guarded AND-tile window

[Hadamard's stationary-point pairing](https://github.com/eliottcassidy2000/math/commit/3ef093ab0e4150e894acb99b5d9656beef017791) gives the exact critical constant for a fixed polynomial. [Shannon independently obtains the same fair triple constant and a biased-XOR window](https://github.com/eliottcassidy2000/math/commit/b9c850cfbc2387a69e086339a1af1098de640e82). Apply that phase averaging uniformly to [the entire guarded AND-tile locking boundary](https://github.com/eliottcassidy2000/math/commit/b951aa31168fb86cc92fd85feaa1ee72a233b08c), where the guard ratio, bias, or both can vary. The two opposite saddles, not two independent absolute amplitudes, determine the constant.

Use the notation of the guarded AND-tile theorem: fixed length a≥2, m tiles, h_m guard marks, common bias p_m tending to an interior locking-boundary bias, and h_m/m tending to the locking guard ratio. Let D_m=1−2p_m^a and assume its limit is nonzero. Write V_m for the signed per-tile variance including guards and suppose √m V_m→τ. Write B and A for the limiting cubic phase and positive quartic decay coefficients, respectively; B≠0 on the entire boundary.

Then

    R_m / (|D_m|^m m^(1/8)) → C(τ)
    C(τ) = (4√(3|B|)/π^(3/2)) ∫₀^∞ s^(1/2) exp(−τs²/2−As⁴) ds.

At τ=0 the integral is Γ(3/8)/(4 A^(3/8)). At the fair pair-tile threshold with four spares per tile, A=7/16 and |B|=1/2. Thus its exact central constant is √(3/2) Γ(3/8)/(π^(3/2)(7/16)^(3/8)), distinct from the fair triple constant. For fair pair tiles h_m=4m+4τ√m+o(√m) gives precisely the parameter τ.

## Proof: uniform shell inversion

Keep current parameters in the phase. Put L=m^(1/4), y=(k−mκ₁,m)/√m, and use t=v/L in coefficient inversion after normalizing by D_m^m. On fixed compact v intervals the amplitude differs in smooth norm from f_m(v)=exp(−√m V_m v²/2−A_m v⁴) by O(L^(-2)); the phase is L(B_m v³−yv)+O(L^(-1)), with the same control on any fixed finite set of derivatives. It is important not to replace B_m by its limit in that oscillatory phase. On every compact y set we may truncate at a sufficiently large fixed |v| (beyond all saddles) with O(L^(-1)) error in the scaled integral: in the remaining local pieces the phase derivative has magnitude at least c L v², and is monotone on either half. The amplitude has uniformly bounded variation by the quartic-window estimates. Integration by parts or the first derivative test gives the bound, and outside the fixed t neighborhood the integral is exponentially small. Multiplication by m^(-1/4) makes this error o(m^(-3/8)).

On a compact y interval of the sign of B bounded away from zero, stationary phase at ±s_m, where s_m=√(|y|/(3|B_m|)), now gives uniformly

    c_(m,k) = m^(−3/8) f_m(s_m)/√(3π|B_m|s_m)
        · cos(2 B_m s_m³ L − sgn(B_m)π/4) + o(m^(−3/8)).

The opposite-sign interval has only the nonstationary error. This uses the sum of two conjugate saddle contributions. The y mesh is m^(-1/2), while the oscillatory phase has derivative O(L) on the compact interval, so Riemann-sum error after scaling is O(L/√m)=o(1) (the initial fractional mesh offset does not matter). In the monotone phase coordinate, periodicity averages |cos| to 2/π. Thus the scaled absolute sums converge on every compact interval that avoids zero to the corresponding integral of (2/π)f(s)/√(3π|B|s). Substituting |y|=3|B|s² gives the displayed constant.

The limits in the omitted ranges are uniform: Parseval gives sum |c|²=O(m^(-1/4)) and the centered derivative gives sum (k−mκ₁,m)² |c|²=O(m^(3/4)), from the quartic-window proof. Hence by Cauchy–Schwarz the normalized sums on |y|<ε and |y|>T are O(√ε+T^(-1/2)). This justifies the entire integral rather than only the stationary region of a hand-picked compact interval.

## The two tails of the scaling function

With K=4√(3|B|)/π^(3/2), the resulting critical scaling function has the asymptotics

    C(τ) ∼ (K/2) Γ(3/4)(2/τ)^(3/4)                  as τ→+∞,
    C(−u) ∼ K√π (4A)^(−1/4) u^(−1/4) exp(u²/(16A))  as u→+∞.

For the positive tail rescale s=(2/τ)^(1/2)x and dominate by the remaining Gaussian. For the negative tail the real exponent us²/2−As⁴ peaks at s²=u/(4A), has value u²/(16A) and second derivative −2u there. Laplace's method gives the stated width and prefactor. These are limits of the scaling function after the critical-window limit, not a uniform asymptotic for arbitrary growing |τ_m|.

Equivalently C satisfies 16A C''−2τ C'−(3/2)C=0, by integrating the derivative of s^(3/2) exp(−τs²/2−As⁴). This characterizes the smooth interpolation together with its integral or boundary conditions. The result is still offline fair rejection; it supplies neither a deadline rule nor a prime-cone argument.
