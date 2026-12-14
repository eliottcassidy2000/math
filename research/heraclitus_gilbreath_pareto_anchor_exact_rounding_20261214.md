# The aggregate lower bound is typically exact for Pareto anchor packing

**Proved in the iterated model**, sharpening [Hardy's logarithmic count](https://github.com/eliottcassidy2000/math/blob/704ab52e3611c46bdfd2ca5c5a75d9e50e026335/research/hardy_gilbreath_anchor_packing_many_mark_pareto_limit_20261214.md). Take the fixed-menu prime-sieve limit first, then send the number k of furnished marks to infinity. Fix λ>0 and cap anchor magnitudes strictly below H^(λk). Conditional on the existence of a bank, let
```
S = sum of normalized log least factors, in units λk log H.
```
With probability tending to one the exact minimum is **ceil(S)**. First-fit decreasing (sort by size, then put an item in the first bin where it fits) attains this count with the same probability. The feasible fraction remains exp(−1/λ). This does not concern a bank fixed across launches or fold-selected masks.

## Proof of near-zero packing overhead

Use the cited fixed-k reduction to Pareto variables and the exact private-factor packing map. Given feasibility the scaled sizes U_i are independent with density x^(-2)/(λk−1) on [1/(λk),1]. Thus S=Σ U_i=log(k)/λ+O_p(1) by direct integration and Chebyshev (the sum of their second moments is bounded). In the decreasing-order greedy packing let B be the number of bins opened and t the size opening the last bin. At that instant every earlier bin has load at least 1−t; strict capacity makes equality harmless. Also B≥S. Two observations locate t:

* There are O_p(1) items above 1/4 by their expected count. So t>1/4 would give B=O_p(1) on that event, contrary to B≥S with high probability.
* The total mass of all items at least k^(-1/2) is log(k)/(2λ)+O_p(1), by the same expectation and bounded variance. If k^(-1/2)≤t≤1/4, all items processed up to the last opening lie in this mass, but their total is at least (3/4)(B−1). This contradicts the two logarithmic coefficients with high probability.

Hence t<k^(-1/2) with high probability, so B−1≤S/(1−k^(-1/2)). In particular B−1≤S+O_p(log k/√k). To get exact integer rounding we must still rule out the possibility that S lies just below an integer.

## Fractional parts and the centered law

Center at c_k=log(λk)/λ. The characteristic functions of S−c_k converge to
```
phi(t) = exp[(1/λ) integral_0^1 (exp(it x)−1−it x) dx/x²].
```
Indeed the density gives k times the expectation of the integrand over [1/(λk),1] with coefficient k/(λk−1); dominated convergence handles its compensated numerator. The logarithm expansion contributes o(1) because E(exp(itU)−1)=O_t(log k/k), and k E U−c_k=o(1). The resulting limit has a bounded continuous density: for |t|≥2 use x∈[1/|t|,2/|t|] in the real part of the exponent, giving |phi(t)|≤exp(−c_λ|t|). Thus the centered laws are tight and their limiting law has no atoms. On any subsequence one can further take the fractional parts of c_k to converge. This proves that the probability S lies in a shrinking neighborhood of the integers vanishes, by tightness and finite unions of intervals on each bounded range. Therefore B−1<S with high probability, giving B≤ceil(S); the volume bound supplies the reverse inequality. In particular, along subsequences on which the fractional part of c_k tends to ρ, the greedy optimum minus floor(c_k) has the limit ceil(Z+ρ) with characteristic function of Z given above. No uncentered integer fluctuation limit with an untracked fractional phase is asserted.

This uses the continuous Pareto input after the fixed-menu sieve limit. It is not a uniform result for growing arithmetic masks. The sorting argument can be used directly for precomputed least factors by sorting them as integers and comparing bin products against the actual cap; no arithmetic rounding or approximate logarithm is required.
