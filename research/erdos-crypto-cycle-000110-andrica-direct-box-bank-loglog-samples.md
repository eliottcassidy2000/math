# 000110 — a direct box-spline Andrica bank with only √X log log X samples

Cycle 177/223. Independent pure analytic arithmetic. Previous session removed the source-grid log, but still sampled the two-dimensional family of partial zero sums. A direct weighted zero sum has no height mesh. Making the convolution order grow slowly also removes the power of log X from the upper zero cutoff.

Consider p∈[X,2X], X=4·10¹⁸·2^j. Set L=log X, a=log(1+1/√(2X)), and even m=20+2 ceil(log₂(L+2)). Let w_m be the convolution of m uniform probability densities on [−1/m,1/m]. It is nonnegative, even, normalized, supported in [−1,1], with max≤m/2 by convolution contraction. K_m=hat w_m=sinc(u/m)^m; |K_m|≤min(1,(m/|u|)^m). This is a physical box-spline, not a surrogate for the zero data.

For x=p+√p the support of y^(−1/2)w_m(log(y/x)/a) lies in [p,(√p+1)²], since a≤log(1+1/√p). It vanishes at endpoints. Its explicit formula main is ≥a√x>.707 (log lower bound and X≥4·10¹⁸). Prime powers with exponent≥2 contribute ≤(3m/2)(L+2)²/(log 2√X)<.001, by the three-candidates-per-exponent estimate and m≤2L; the bound decreases for L≥42. Trivial zeros are geometrically negligible.

## New log-log height cutoff
Let T=2m/a. Under RH the zero term is
Z(y)=a Σ_γ K_m(aγ)e^(iγy), y=log x.
For |γ|>T use a(m/(aγ))^m. Integrating the decreasing majorant against N_both and dropping its negative lower boundary term gives
tail ≤ m^(m+1)/2 ∫_(2m)^∞ u^(−m)log(u/a+2)du
≤ m²/(m−1) · 2^(−m) L.
Here log(2m/a+2)+1/(m−1)≤L for X≥4·10¹⁸, using m≤2L and 1/a≤2√(2X). By 2^m≥2²⁰(L+2)² and m≤2L this bound is less than 4/2²⁰<.000004. Thus the entire zero tail beyond T=O(√X log log X) is absolutely negligible, independently of any cancellation premise. Unlike a fixed fourth-power kernel, increasing the order here controls the tail without a power of log X.

## A single one-dimensional grid
Let Z_T be the finite sum with |γ|≤T. Its j-th y-derivative is bounded by A T^j with A=a N_both(T), since |K_m|≤1. Apply cycle 109's overlapping central interpolation to Z_T, with spacing h≤1/T and stencil order 2s, s≥ceil(log₄(A/.005)). The remainder ≤A/4^s≤.005; s=O(log log X). Use one shared grid across [log X,log(2X+√(2X))] including the s-node halos. Demand that the interpolation polynomial in every central cell be ≤.69, e.g. check all its Bernstein coefficients by interval arithmetic on the signed samples of Z_T. This condition is a finite set of scalar inequalities; it is NOT asserted to follow from the earlier .315 partial-sum condition. It is a different, compressed conditional certificate.

Then Z(y)≤.69+.005+.000004=.695004 throughout the p-block. The main >.707 minus prime powers <.001 and negligible trivial terms forces an interior prime. The verified prefix completes Andrica if RH and these certificates hold for all dyadic blocks. The number of distinct scalar samples per block is O(T+s)=O(√X log log X), with no height grid and no power of log X. The cost of evaluating each sample, the needed precision, and proving validity for infinitely many dyadic blocks are separate arithmetic tasks.

## Archive roots
* [Raw-carrier box-spline Fourier–Poisson duality THM4392](../01-canon/theorems/THM-4392-lrc14-raw-carrier-box-spline-fourier-poisson-duality.md): same local convolution/dual sinc mechanism, now used with increasing order while support stays fixed.
* [Twin-deficit compact Volterra log inverse](./twin-deficit-compact-volterra-logarithmic-inverse.md): width versus smoothing order is a real resource, not an unmeasured approximation.
* [Charged recurrence memory](../05-knowledge/results/charged_recurrence_memory_20261028/memory.py): retain one actual weighted register instead of all its conditional addresses.
* Weil's mixed-layer box-spline law and Gauss's unequal child boxes motivate repeated convolution with fixed physical support. Here the gain is high-order tail and query dimension, not a stronger arithmetic premise.
