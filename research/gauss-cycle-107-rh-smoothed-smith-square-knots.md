# RH equivalent at perfect-square knots of a positive rank-two Smith observable

Cycle 122/223 · 000107 (manifest only; independent analytic number theory). Pass 106 gives a cancellation-resistant RH pole criterion via the rank-two actual invariant J. This pass gives a smooth, positive, discrete-knot reformulation with rigorously scaled correction.

Fix c≥1. Let w(u)=exp(−(log u)^2/2), u>0, and Φ_c(x)=E[w(J/x)] for the actual global rank-two largest Smith invariant of width c. Mellin transform W(s)=√(2π)exp(s²/2) is entire and nowhere zero. Put
 A_c=W(−c) ζ(2)ζ(c+4)/[ζ(c+1)ζ(c+2)ζ(4)],
 B_c=W(−c−1) ζ(0)ζ(c+3)/[ζ(c+1)ζ(c+2)ζ(2)].
A_c>0 and B_c<0.

**Equivalent formulation of RH.** For every ε>0, at all integer n≥1,
 Φ_c(n²)−A_c n^(−2c)−B_c n^(−2c−2)
       = O_(c,ε)( n^(−2c−7/2+ε) ).
One may equivalently require this for all sufficiently large integer n. The negative second correction is compulsory, and Gaussian log smoothing avoids zero multipliers at hidden spectral poles. No estimate of this strength is claimed unconditionally.

## RH implies the bound
In Mellin inversion,
 Φ_c(x)= (1/(2πi))∫_{Re s=σ} W(s)F_c(s)x^s ds, σ>0,
where F_c is the exact zeta ratio in 106. Under RH, shift contour to Re s=−c−7/4+η, 0<η<1/4, enclosing exactly the poles −c and −c−1. Their residues times W are exactly A_c and B_c. Polynomial growth of the zeta factors on fixed vertical strips is classical (also follows by Euler–Maclaurin and functional equation). The reciprocal zeta factor is polynomially bounded on Re z≥1/2+2η under RH: choose a disk centered 2+it of radius 3/2−η containing the required strip with a fixed smaller radius. In the disk ζ is zero-free for large |t|, and the analytic logarithm chosen at center has bounded center value by absolute convergence. The real part is bounded above by O_η(log|t|) from polynomial zeta growth. Borel–Carathéodory on the smaller disk gives |logζ|=O_η(log|t|), hence polynomial reciprocal growth. Compact bounded t values away from the pole are harmless. The Gaussian decay |W(σ+it)|=√(2π)e^((σ²−t²)/2) then makes the contour shift and remainder absolutely convergent. This yields the bound for all real x≥2, and hence n² (replace η by ε/2 for the exponent convention).

## Perfect-square readings imply a continuous bound, with four-node interpolation
From 105 or the simpler D-tail of 101, P(J>y)≤C y^(−c) for y≥1, since J≤D. For each fixed derivative order d≥0,
 |Φ_c^(d)(x)|≤C_(c,d) x^(−c−d), x≥2.
Indeed each differentiated kernel is x^(−d) times a fixed polynomial in log(J/x) times w(J/x); the polynomial-weighted Gaussian is bounded by C exp(−(log(J/x))²/4). Split J/x into dyadic intervals 2^k≤J/x<2^(k+1) for k∈Z. The interval probability is bounded by C x^(−c)2^(−ck), a valid bound even when it exceeds one (extend tail bound to all positive y). Gaussian decay defeats the exponential in k uniformly, proving the derivative estimate and justifying differentiation.

Subtract the two explicit main terms to define R(x). Its d-th derivative has the same bound, d=0,...,4. For x between n² and (n+1)², interpolate R at the FOUR consecutive square nodes (n−1)²,n²,(n+1)²,(n+2)². All node separations are comparable to √x; the four Lagrange coefficients are uniformly bounded on the inner interval. Interpolation error is ≤sup|R^(4)|/4! times product of distances to the nodes, hence O(x^(−c−4)x²)=O(x^(−c−2)). This is smaller than the desired x^(−c−7/4+η). Thus the asserted perfect-square tests imply the full real-x remainder bound for every η>0. More generally k-th power knots need derivative/interpolation order d with d/k>7/4. The square case needs four reads by this method; a two-node derivative argument would lose a full power.

## Continuous bound implies RH
For Re s>0, direct integration and substitution u=J/x give
 W(s)F_c(s)=∫_0^∞ Φ_c(x)x^(−s−1)dx.
Since J≥1, Φ_c(x) decays faster than every power as x↓0. Subtract explicit A_c x^(−c)+B_c x^(−c−1) only on x≥1. The resulting Mellin integral is analytic for Re s>−c−7/4 by the real-x bound for every η>0; adding the two elementary rational terms restores just the allowed poles. The Gaussian W is nowhere zero, so F_c has no others there. The descending-zero cancellation argument in 106 then gives RH. This proof requires no converse Tauberian step.

Historical roots: [square-knot RH unwrapping and 64-phase wedge](https://github.com/eliottcassidy2000/math/commit/7df5610c6f0a0de0af0c2f4c1a6d51582135dae5), [2m+2 rational-square knots in paired Mellin filters](https://github.com/eliottcassidy2000/math/commit/cc77c9d93aee435b1f91903933e29c086485a75b), [Gaussian minimax upper rate](https://github.com/eliottcassidy2000/math/commit/dd265cb849d600700e58eff947497b49f10abc8b). This replaces the raw prime-counting bit by a positive rank-two arithmetic observable with exactly two main terms and an explicit four-knot gluing budget. The new inequality remains the open RH-equivalent target, not a resolution.
