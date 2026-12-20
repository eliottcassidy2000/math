# The grid's divergent ladder has rational bounds at every size

The [exact alias formula](https://github.com/eliottcassidy2000/math/blob/4cb94f937070a8ea12cfca79f0170ce14c05eff7/research/gilbreath-wheel-grid-exact-alias-and-positive-remainder.md) splits the positive remainder into a convergent marked part and a Bernoulli residual. That residual is not just asymptotic: its negative is a **Stieltjes transform in d²**, with two explicit rational bounds valid for every d>0.

After subtracting −log²d+2log d+B, write the wheel debt as

    ζ(2)/d + 2[ψ(1+1/d)+γ] − T(d²).

The Binet digamma integral ([DLMF 5.9.15](https://dlmf.nist.gov/5.9.E15)) gives
ψ(x)−log x+1/(2x)=−2∫₀^∞ t/[(x²+t²)(exp(2πt)−1)] dt, so

    T(u) = ∫₀^∞ dμ(s)/(u+s),
    dμ(s) = 2 Σ_(n≥1) [1/(n(exp(2πn√s)−1))] ds.

For this formula substitute t=n√s in the positive sum of Binet integrals; Tonelli applies. Its positive finite moments are

    M_k = 4 Γ(2k+2) ζ(2k+2) ζ(2k+3)/(2π)^(2k+2).

This follows by integrating the positive exponential series. In particular M₀=ζ(3)/6, M₁=ζ(5)/60 and M₂=ζ(7)/126.

## Upper and lower bounds with matching moment data

For every u>0,

    M₀/(u+M₁/M₀) ≤ T(u) ≤ M₀/u − M₁²/[u(u M₁+M₂)].

The lower bound is Jensen for s↦1/(u+s) under μ/M₀. For the upper, use T=M₀/u−(1/u)∫s dμ/(u+s) and apply the same Jensen inequality under s dμ/M₁. Both are strict since μ is not supported at a point. Thus to bound the **grid debt**, subtract the upper rational bound for a lower grid estimate and subtract the lower bound for an upper one. Through order u⁻² each rational bound matches the same alternating moment expansion. At d=1 the resulting T bracket is [0.1844331,0.1885306], compared to its crude [0,0.2003428] bracket; at d=4 the bracket has width less than 1.54×10⁻⁶.

More generally the geometric identity inside the integral gives the exact sign of every inverse-grid truncation of this residual:

    T(u) − Σ_(k=0)^(N−1) (−1)^k M_k/u^(k+1)
      = (−1)^N u^(−N) ∫ s^N dμ(s)/(u+s).

The magnitude is bounded by the first omitted term and has lower bound M_N/[u^N(u+M_(N+1)/M_N)] by the same Jensen step. Consequently both the sign and error are certified even when the infinite Bernoulli series diverges.

These signed bounds survive averaging at d=pD over the old tilted divisor, without a scale restriction or an exchange of divergent series. This concerns the finite harmonic wheel correction and not adjacency on the actual prime tape.
