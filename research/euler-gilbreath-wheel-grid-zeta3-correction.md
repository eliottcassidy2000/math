# The next grid debt has no logarithm: it is a ζ(3) term

The [exact logarithmic grid debt](https://github.com/eliottcassidy2000/math/blob/f91d32263f9e0d792a40b05ccfef6214cece9d7f/research/gilbreath-wheel-grid-exact-log-debt-and-mixed-finite-differences.md) can separate one more endpoint channel. With its notation,
[
 E(d)=-\log^2 d+2\log d+B+\frac{\pi^2}{2d}
       -\frac{13\zeta(3)}{6d^2}+O(d^{-3}).
]
In particular the former O(log d/d²) does not conceal a log d/d² term.

The real part of the offset filter at the left endpoint is
`−log t−(log(2π)+1)+(13π²/6)t²+O(t⁴)`: the log-sine contributes π²/6 and the omitted h=1 cosine contributes 2π². Squaring gives A t² log t with A=−13π²/3. The imaginary part is analytic at the left endpoint and contributes no such singularity. Reflection produces exactly the same A(1−t)²log(1−t) at the right.

In addition to the earlier log and log² terms subtract these two new functions globally. The new residual is analytic plus O(t⁴ log t) with the corresponding differentiated expansions at each endpoint; in particular its fourth derivative is integrable. Euler–Maclaurin gives only endpoint and 1/d terms through order 1/d², with error O(d⁻³). For each subtracted quadratic logarithm differentiate the power-grid formula at s=2:
[
 \sum_{j=1}^{d-1}(j/d)^s-d/(s+1)
   =\zeta(-s)d^{-s}-1/2+s/(12d)+O(d^{-3}).
]
The estimate is analytic and uniform in a fixed small complex disk about 2, by the Hurwitz tail expansion, so it may be differentiated at the same error. Since ζ(−2)=0, no log d/d² survives. The coefficient is 2A(−ζ′(−2)), which equals −13ζ(3)/6 by the zeta functional equation. Subtracting these quadratic logarithms does not change the constant and 1/d coefficient in the earlier formula: both functions vanish at both endpoints, and their endpoint derivative contributions in the residual cancel their own Euler–Maclaurin 1/d terms.

In the tilted-divisor refinement of the earlier note, the single-prime numerator consequently has an additional term −13ζ(3) E[D⁻²]/(6p²) with remainder O(p⁻³), uniformly in the existing wheel. This follows directly by substituting d=pD and using D≥1.

Numerical check: after removing all earlier terms and multiplying by d², the values at d=64, 256, 1024 are respectively −2.57112847, −2.59603224, −2.60234548, approaching −2.60445662. This prices the harmonic wheel model, not occurrence among consecutive primes.
