# Saving a shift in the growing four-tetrahedron phase laws

December 10, 2026. Combine [Gauss’s retained quadratic kernel](https://github.com/eliottcassidy2000/math/commit/f84afb8f0b6eb11c0b5a23f21215c9253ace416e) with [Parmenides’s joint dyadic calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796901482032179) and [Heraclitus’s critical phase argument](https://github.com/eliottcassidy2000/math/commit/8fcbfd459115c9be93017a2bc2ee7642a61b77fc). The resulting strict exponents are 1/153 for the joint dyadic law and 1/78 for fully critical odd phases. Both statements are almost-all, with one shorter summand; neither gives pointwise coverage.

For N in (X,2X], put f(t)=4t³−t, Z=X^(1/3), P=Z/R and L=P^(4/5). Use three smooth physical lengths Z and one length RL, as in the cited notes. The shorter physical length is X^(4/15)R^(1/5).

* **Dyadic R≤X^η, η<1/153.** The weighted ordered phase distribution is TV-close to uniform on the R³ compatible phases for almost every target, with power-saving exceptional fraction and TV error for fixed slack. The average squared relative phase error over targets and compatible phases is O_ε(X^(−1/60+ε) R^(51/20)).
* **Fully critical R≤X^η, η<1/78.** Assume gcd(R,6)=1 and every local coordinate is a critical root modulo each prime power of R. For a prescribed phase c, all but O_ε(λ^−2 X^(59/60+ε) R^(−7/10)) of the targets eligible mod R² have relative error ≤λ against its positive local main term. A union bound over all eligible fully critical phases retains the same strict exponent and a power saving.

## Uniformity of the kernel bound

For dyadic phases divide the shifted polynomial by R; for fully critical phases divide by R². In either case the four resulting polynomials have one common cubic leading scale A, with A=R² or R (the leading coefficient is 4A). On the three long physical supports their derivatives are ≍AP² and positive; on the shorter support the value range is O(AL³). These assertions hold for different phases with the same smooth physical cutoffs because c_i/R stays bounded. Thus in each mixed moment involving one long slot and the short slot the positive long shift is h≪L³/P², with no factor of R.

For the difference kernel Φ=Σ_h Φ_h, set D=Σ_h |Φ_h|² and B≍L³/P². Then |Φ|²≤BD. For a nonzero Fourier frequency m of D, the three-coordinate equation is
     
    m = h(x−y)[12A(x+y+h)+2b],

where b is the quadratic coefficient of the given integral cubic. The two integer divisors h and x−y of m determine x+y since A≠0. All frequencies have polynomial size in X, uniformly in R, so every nonzero coefficient is O_ε(X^ε). Its zero coefficient is O(BP). Likewise each frequency of Φ is positive, is divisible by h, and has at most one x at fixed h by monotonicity of the quadratic on the long support. Hence the zero coefficient of |Φ|² is O_ε(BP X^ε). All coefficients in question are nonnegative, so integrating BD|Φ|² gives O_ε(B³P² X^ε), uniformly in R. This is precisely the shared-shift test, not three estimates with coefficients treated independently.

Gauss's same fourth/eighth-moment Hölder step gives O_ε(X^ε(PL²+P^−1 L^(9/2))) for each mixed sixth moment. Using one at a time, |S₁S₂S₃|²≤(|S₁|⁶+|S₂|⁶+|S₃|⁶)/3, the outer squared integral is

    O_ε(X^ε A^(1/4) P³L² (P^(3/4)/L + (L/P)^(1/4)))
      = O_ε(X^ε A^(1/4) P^(3−1/20)L²).

Here the larger denominator cutoff is U=P^(1−δ) and the standard factor P^(δ/4) in the long Weyl supremum is absorbed in ε; A≪U with power slack in both claimed ranges. For both normalizations the original two-scale estimates apply with arc width inversely proportional to AP³. The intermediate squared integral is O_ε(X^ε P³L² A^−1 V^−1), V=L^(1−δ), smaller than the outer bound. The normalized frequency and Poisson arguments depend only on the physical cutoffs and cubic scale, not on the original choice L=P^(10/13); L=P^(4/5) still gives polynomial slack in all completions. The major relative errors are again power-saving from the grouped tails, and smaller than the respective stated squared-average bounds (for example use the 1/4 Rankin exponent as in the critical calculation).

## The two different normalization bills

For the dyadic case the real main scale is L/R², with the common local product and an injective target frequency at each fixed phase. Divide by its square, sum over R⁴ choices and divide by X R³. This gives X^(−1/60+ε) R^(5/2+1/20), with the local X^ε loss absorbed. Mean square controls TV by Cauchy–Schwarz and Markov.

In the critical case the main scale is L/R with a positive local product, and target frequency is injective on the eligible progression. Divide by its square to get O_ε(X^ε P^(3−1/20)R^(9/4))=O_ε(X^(59/60+ε)R^(−7/10)). Dividing by X/R²+O(1) gives X^(−1/60+ε)R^(13/10). There are at most 16^ω(R)=O_ε(R^ε) fully critical phases, and any nonempty family of eligible progressions has union size at least X/R²+O(1); the same normalized bound therefore suffices simultaneously up to ε. No intermediate-arc assertion for partially critical boxes is used.

The transfer retains the same marked difference coordinate that made the fixed-phase estimate better. Dropping the coordinate before applying Cauchy reverts to the older H-loss and neither improved exponent follows.
