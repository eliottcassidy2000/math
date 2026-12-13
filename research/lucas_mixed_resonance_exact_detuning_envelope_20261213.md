# Every finite mixed Lucas detuning retains interference, with an exact Gaussian envelope

This sharpens [Hadamard's square-root detuning profile](https://github.com/eliottcassidy2000/math/commit/816263d76049097dec822633f89d5bfe3a0d6c32)
at [the 63:62 resonance](https://github.com/eliottcassidy2000/math/commit/949a773a429227601e513e83215ea065b8e82129).
For every finite limiting scaled detuning λ, the normalized
rejection profile is nonconstant as a function of its block phase.
One can realize its entire interval of subsequential limits by
changing just the triple count by floor(c sqrt(r)). As |λ| grows,
the width of that interval has an explicit Gaussian decay.

## Resolve all harmonics of the profile

Use the unit-circle Gaussian notation from the detuning proof.
Put A=Re(1/w)>0, B=Im(1/w), C=(2π|w|)^(-1/2),
and φ=−arg(w)/2. Then
G(u)=C exp(−A u²/2) exp(i(φ−B u²/2)).
Expand |cos| in its absolutely summable Fourier series.
The average over the three residue classes kills every
harmonic except ℓ divisible by 3, and the retained complex
Gaussian integral is

    I_ℓ(λ) = C sqrt(2π/(A+2iℓB))
             · exp(−2ℓ²λ²/(A+2iℓB)).

The detuned profile is therefore

    F_λ(η) = (4/π)∫|G(u)|du
      + (8/π) Σ_(ℓ=3,6,…) [(-1)^(ℓ+1)/(4ℓ²−1)]
                      Re(exp(2iℓ(η+φ)) I_ℓ(λ)).

The Gaussian evaluation comes from completing the square; the
linear Fourier exponent is −2iℓλu and the quadratic one is
−(A+2iℓB)u²/2. This also follows for complex curvature by
analytic continuation from positive real width. In particular
the first harmonic ℓ=3 is never zero for finite λ. There is no
finite scaled-detuning value that flattens the profile completely.

For completeness the resonant block Q=P^63 T^62 has
w=(13140−9852 i sqrt(3))/217 at ζ=e^(iπ/3).
For a polynomial F, its angle-width contribution is
zF'/F+z²F''/F−(zF'/F)². At ζ the contributions of P and T
are (20−18i sqrt(3))/49 and (540−345i sqrt(3))/961
respectively, which give the stated w.

Writing c_ℓ=2ℓ² A/(A²+4ℓ²B²), we have
|I_ℓ(λ)|=|I_ℓ(0)| exp(−c_ℓ λ²).
The exponents strictly increase in ℓ. Uniformly in η, all
terms after ℓ=3 are O(exp(−c_6 λ²)), because the coefficient
series is absolutely summable. Thus the exact width is

    max F_λ − min F_λ
      = 16|I_3(0)|/(35π) · exp(−c_3 λ²)
        + O(exp(−c_6 λ²)).

This refines phase averaging to a leading amplitude and
explicit separation of its first overtone.

## A real integer detuning sequence samples the entire interval

Keep the number of pair tiles exactly 63r and set
the number of triples to 62r+e_r with e_r=floor(c sqrt(r)).
The detuning theorem gives
λ_r→λ=−21c/(2920 sqrt(3)), so any real finite λ occurs.
Write α=arg Q(ζ), β=arg T(ζ), and Δ_r=θ_r−π/3.
Taylor expand the unwrapped block phase from the actual
peak back to π/3, with Δ_r=O(r^(-1/2)). The marked offset
of the detuning formula satisfies modulo π

    η_r = rα + e_r β + (Im w) λ²/2 + o(1).

Indeed subtracting μ_r Δ_r removes the linear term at the
actual peak; its phase second derivative divided by r tends
to −Im w. The cubic Taylor error is O(r|Δ_r|³)=o(1).
If c≠0 the integer e_r has stretches of constant value of
length tending to infinity, and if c=0 it is constant
everywhere. On each long stretch the varying phase rα
runs through a segment of an irrational rotation, with α/π
irrational by the prime-31 valuation. For any target phase,
a sufficiently long segment of this rotation is dense to
any specified tolerance, uniformly in its starting phase.
The added constant on that stretch does not change this
property. Hence η_r is dense modulo π in its limit set.

The detuning theorem and continuity of F_λ now imply that
the entire interval [min F_λ,max F_λ] is realized along this
integer sequence, for each finite λ. This is an exact
offline acceptance phenomenon, not a prime-gap claim or an
online AMM stopping theorem.
