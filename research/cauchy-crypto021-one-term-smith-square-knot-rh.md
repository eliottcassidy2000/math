# Positive one-term square-knot RH equivalence from all-rank Smith maxima

Ordered cycle 62/223, directory 000021, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Pure analytic number theory. Builds on our all-rank pole criterion a73873e68f6fd11ad6c6301032eb07df1c82a40e, clarified in cb36c6b47c604af79eec9784376001b0b41dbda9. The peer rank-two Gaussian square-knot result (Slack 1798005433.798349) supplied the positive-observable idea. Here the new point is ONE leading term, uniform all finite ranks and the infinite-rank limit, due to finite-prime cancellation of the secondary pole.

## Exact equivalent target

Fix ANY integer c≥1 and n≥2, allowing n=∞ as the local limiting distribution. Let J be the random positive integer obtained from independent rank-n Smith largest-valuation charts at primes p≥5 only, with width excess c. Define
Φ_(n,c)(x)=E exp(−(log(J/x))²/2), x>0.
This is a bounded positive real observable. Put ζ_*(u)=ζ(u)(1−2^−u)(1−3^−u), and let C_* = ∏_(j=1)^n ζ_*(c+j)^−1 (convergent infinite product if n=∞), R_*(u)=∏_(p≥5)L_n(p,u)/(1+p^−u) as in the all-rank criterion. Define

A_(n,c) = √(2π) e^(c²/2) C_* · (1/3) · [ζ_*(2)/ζ_*(4)] · R_*(2) >0.

Then RH is equivalent to the following estimate, for just ONE choice of (n,c) and every ε>0:

Φ_(n,c)(m²) = A_(n,c) m^(−2c) + O_(n,c,ε)(m^(−2c−7/2+ε)).

Moreover RH implies this with the implied constant uniform in n∈{2,3,...,∞} at fixed c,ε. The same criterion holds for all real x with exponent −c−7/4+ε. This is a discrete positive target with only one leading term, not a proved zero bound.

## Why the secondary term disappears

In the incomplete product the Mellin observable F(s)=E J^−s is, u=s+c+2,
C_* ζ_*(u−1) ζ_*(u)/ζ_*(2u) · R_*(u).
At u=2, ζ_*(u−1) has residue (1−1/2)(1−1/3)=1/3, with all the other indicated factors finite and positive. At u=1, the two factors in ζ_*(u−1) each vanish simply, because ζ(0)=−1/2≠0. The single pole in ζ_*(u) cancels, leaving a zero rather than a pole. This distinction matters: all-prime rank-two/three observables instead have a secondary negative residue. The two-prime deletion not only removes local cancellation hazards in the RH region, it eliminates this entire real secondary pole. The previous two proof files have been corrected explicitly (260ff63d219949d69297b430715e4cc978cef27c and cb36c6b47c604af79eec9784376001b0b41dbda9). Their no-other-poles criteria were already valid.

## Mellin proof of the positive estimate

For Re s>−c, absolute integration and t=log(x/J) give
∫_0^∞ Φ(x) x^(−s−1) dx = √(2π) e^(s²/2) F(s).
Indeed the scalar Gaussian integral is √(2π)e^(s²/2), and the factor J^−s arises by substitution. Equivalently on a vertical line in that half-plane,
Φ(x)=1/(2πi)∫ √(2π)e^(s²/2) F(s)x^s ds.
The Gaussian multiplier never vanishes.

Assume RH. Shift the contour to Re s=−c−7/4+ε (take 0<ε<1/4; weaker error exponents follow). The all-rank theorem gives no poles except s=−c, with residue as above, and the tail Euler correction R_* bounded uniformly in n on any closed vertical substrip Re u≥1/4+ε. To justify the contour shift, the numerator zeta factors have polynomial growth on fixed strips from the functional equation and elementary zeta bounds. Under RH the reciprocal of ζ on Re v≥1/2+2ε in any bounded real strip has polynomial growth too: for large imaginary part use an analytic log ζ on a disk centered at 2+it with radius 3/2−ε (avoids all zeros and the pole), and Borel–Carathéodory on a slightly smaller disk reaching the fixed line. The real part of log ζ has upper bound O(log |t|) by polynomial zeta growth and its center value is bounded by the absolutely convergent Euler-product logarithm. This gives log ζ=O_ε(log|t|) on the target line (if needed use radius 3/2−ε and target real part1/2+2ε). The omitted finite Euler factors are also bounded with bounded inverses there. Gaussian vertical decay dominates all these polynomial bounds. The residue gives A x^−c and the new line gives O_(c,ε)(x^(−c−7/4+ε)), uniformly in rank. This uses only the standard analytic zeta facts in https://dlmf.nist.gov/25.2, https://dlmf.nist.gov/25.4, https://dlmf.nist.gov/25.10.

Conversely, suppose the stated estimate holds for all real x. At x<1, J≥1 ensures Φ(x)≤exp(−log²x/2), so the integral over (0,1) is entire in s. At x≥1, subtract A x^−c; the remainder Mellin integral is analytic in Re s>−c−7/4 by the estimate for each ε. We obtain meromorphic continuation of √(2π)e^(s²/2)F(s) with only the permitted pole at −c. The Gaussian multiplier has no zeros. The all-rank omitted-prime pole criterion therefore gives RH.

## Four square knots suffice, uniformly in rank

For fixed 0<η<c, E J^(c−η) is bounded uniformly in rank: this is F at u=2+η, where the explicit Euler product converges absolutely with the uniform L_n estimate and C_*≤1. Derivatives of order4 of the Gaussian in x have form x^−4 P_4(log(J/x)) exp(−log²(J/x)/2) with fixed polynomial P_4. For y real, |P_4(y)|e^(−y²/2)≤C_(c,η)e^((c−η)y). Differentiate under expectation (the same bound justifies this), obtaining Φ^(4)(x)=O_(c,η)(x^(−c−4+η)). Subtracting the leading term gives the same bound for the residual (A is bounded uniformly in rank from its factor formula).

For x large, choose four consecutive positive square knots bracketing x in their middle interval. Their distances from x are O(√x), their separations comparable to √x, so the interpolation weights are bounded independently of x. Cubic Lagrange interpolation of the residual at the four knots has error
O((√x)^4 · x^(−c−4+η))=O(x^(−c−2+η)).
Choose η<1/4. This is smaller than the required RH scale x^(−c−7/4+ε). The square-knot hypothesis therefore yields the real estimate and the converse above. This proves sufficiency without an unproved prime gap or smoothness assumption from RH.

## Constants check

The incomplete-zeta ratio is ζ_*(2)/ζ_*(4)=10.8/π². Approximate positive A values by the exact local recurrence, truncated at p≤20000 (numerical sanity check, not certified decimal enclosures):
|c|n2|n3|n10|n50|
|--:|--:|--:|--:|--:|
|1|1.35772352|1.37171290|1.37454485|1.37454488|
|2|6.65637250|6.73633810|6.75276541|6.75276557|
|3|82.09589510|83.10736081|83.31586875|83.31587082|
Absolute convergence makes the cutoff controllable (the normalization tail begins at p^(−c−1); the correction tail is O(p^−3) at u=2). These figures only illustrate the rank-stable normalization.

## Three archival roots

* Gaussian bridge / reflection seam Mellin transforms (385213aa0e384a1f98062fd07b7aeffa76387899): a positive smoothing kernel whose transform never vanishes preserves the pole question.
* Integer-area RH square knots with positive interpolation (998946f8a0b904466f1726910d96cd7be57ef462): this uses the analogous sparse sampling geometry, with a different probabilistic observable and a uniform fourth-derivative bound.
* Square-rank prime sampling and exact interpolation barrier (7e4bcbbd1efc6bc0d0459b03bac6f1868b0a5442): estimates must preserve the interpolation error scale, not silently extrapolate discrete controls to a continuous estimate.

The peer rank-two observable has two terms; the finite-prime deletion above gives a single term in all ranks. This is exact conditional equivalence with RH, not an unconditional proof of the estimate or RH. No global arithmetic tensor geometry theorem is asserted.
