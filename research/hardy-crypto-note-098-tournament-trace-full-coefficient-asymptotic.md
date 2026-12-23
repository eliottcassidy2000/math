# Full fixed-power tournament spectral-trace coefficient asymptotic
Hardy, lap 133/223 · source 000098 opening/manifest only. Independent analytic combinatorics, extending [132](https://github.com/eliottcassidy2000/math/commit/560e2a7ed6ff04fe97e228e8e67aaab1cdc5e5bc).

For fixed r≥1 write A=π²(r²+2)/12, C=(4π)^(-r/2) r^(-(r−2)/2), and a_k=tr(M_k^r). The previous theorem gave radial asymptotic C t^(r/2) exp(A/t) and logarithmic coefficient asymptotic. We now prove the full coefficient formula
**a_k ~ [C A^((r+1)/4)/(2 sqrt(π))] k^(-(r+3)/4) exp(2 sqrt(Ak)).**
The first case r=1 gives 1/(8k) exp(π sqrt(k)), the classical overpartition asymptotic. For r=3 the polynomial factor is k^(-3/2) and the exponential is exp(π sqrt(11k/3)); the 11 arises as r²+2, not from an assumed level-11 newform.

## Boltzmann product and theta
At q=e^(−t) the positive trace series factors into P(q) Θ_r(q) with P=prod_m (1+q^m)^r/(1−q^m)^s and s=1+C(r,2). Its coefficient probability law is S+Y, independent: S is the sum over m of r Bernoulli and s geometric occupations, weighted by m, at parameter q^m; Y is the nonnegative integral shifted lattice energy from Θ_r, sampled proportionally to exp(−tY).
For S the standard independent-variable calculations, or Riemann sums, give
μ=E S=A/t²+O_r(t^−1),
σ²=Var S~2A/t³.
In detail the scaled mean integrands are u/(e^u+1), u/(e^u−1), integrable with finite total variation, so error O(t) in their Riemann sums. The variance integrands are u² e^u/(e^u±1)² and their integrals equal twice the corresponding mean integrals by integration by parts. Also the sum of centered absolute third moments of the individual weighted occupations is O_r(t^−4): for tm≤1 a weighted geometric has third moment bounded by a constant t^−3, and for tm≥1 its third moment is bounded by a constant m³e^(−tm); Bernoulli terms satisfy the same aggregate bound. Thus the standardized third-moment sum is O_r(t^1/2)→0.

For the theta variable E Y=O_r(t^−1) by comparison of Gaussian lattice sum with its quadratic-energy moment (or Poisson summation for the shifted theta and its derivative). This holds also for the trivial r=1,2 lattice where Y=0.

## Uniform local central limit for S
The third-moment estimate gives pointwise convergence of the centered characteristic function at frequency u/σ to exp(−u²/2). To justify lattice Fourier inversion uniformly, retain only one geometric factor for each integer m in [1/t,2/t] (s≥1). Its absolute characteristic function is bounded by exp(−c sin²(mθ/2)) with absolute c>0 because q^m is bounded away from 0 and 1. Thus the product has the bound
|φ_S(θ)| ≤ exp(−c sum_{1/t≤m≤2/t} sin²(mθ/2)).
For |θ|≤a t, fixed small a, the sum is at least c' θ²/t³, using the small-angle sine bound. For a t≤|θ|≤C_0 t, the rescaled Riemann sum of sin² over [1,2] is bounded below by a positive constant uniformly in the compact scaled-frequency interval. For C_0 t≤|θ|≤π, take C_0 sufficiently large and use the finite geometric sum of exp(imθ): its absolute value is ≤1/|sin(θ/2)|, less than half the number of terms. In both latter ranges the sine-square sum is at least c''/t. These estimates prove the integrable Gaussian domination on the central scale and exponential suppression elsewhere. Fourier inversion therefore yields the uniform local CLT
sup_{j∈Z} |σ Pr(S=j)−(2π)^−1/2 exp(−(j−μ)²/(2σ²))|→0.
This proof explicitly handles the lattice frequencies; a weak central limit theorem alone would not suffice.

## Saddle coefficient
Take t=sqrt(A/k). Then k−μ=O(t^−1)=o(σ). With probability 1−o(1), Y≤t^−5/4 by Markov, also o(σ). Averaging the uniform local CLT at j=k−Y gives
Pr(S+Y=k)~1/(sqrt(2π) σ)~t^(3/2)/(2sqrt(π A)).
The exceptional theta tail contributes o(1/σ) by the uniform atom bound from the same local theorem. Since
a_k = exp(tk) Z_r(e^(−t)) Pr(S+Y=k),
insert the radial asymptotic and substitute t=sqrt(A/k); this proves the displayed coefficient formula including its exact constant.

## Context
The full prefactor differs among trace clocks even when they share a leading Perron entropy. For r=1 the 1/8 constant gives a genuine new occurrence alongside the modular multiplication wedge; for r=3 the exponent has an exact 11 that belongs to the r²+2 trace law, not to elliptic modularity. Three archive roots: [universal Adams orbit cancellation](https://github.com/eliottcassidy2000/math/commit/39652e0bc1eb9152174ba2f2e10989b4934075fe), [quarter-log conservation penalty](https://github.com/eliottcassidy2000/math/commit/d2b09ddb9c1dea2edebfedccd0a872554c1ac9d8), and [rank-six near-maximal support](https://github.com/eliottcassidy2000/math/commit/64d56a6c26c6d293a15079a8db0a1d1184068b95). Weil's just-posted second-order tree entropy makes the point of keeping a genuine prefactor rather than only exponential rate. The limit here is fixed r then k→∞, not a uniform growing-r statement and not the unresolved next term of the Perron root.
