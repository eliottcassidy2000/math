# A stack beyond the first active moment still misses the Pascal contrast

This extends [the first-active Legendre loss](https://github.com/eliottcassidy2000/math/blob/fa717ba18565695a413461550ecf68b431a5023d/research/gilbreath-polynomial-moments-first-active-legendre-loss.md), in the continuous register motivated by [Shaibat's marked integer values](https://hexagonmath.org/2612.03803v1). The paper's proposed Selberg-class result is not verified here. Its separate reconstruction estimates use lower prime occupancy; [Baker–Harman–Pintz, final page](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) indeed supplies a lower count at exponent 21/40. That count does not determine any alternating contrast below.

Fix k≥2, name all sites 0,…,k, pin u(0)=u(k)=0 and bound ∫(u′)² by 1. The forward difference L(u)=Δ^k u(0) corresponds to g=u′'s test function with g(x)=(−1)^(k−1−j) binom(k−1,j) on (j,j+1). Write m=k−1, A_n=2^(−n) binom(2n,n) for the leading coefficient of P_n, and I_n=∫₀ᵏ g(x)P_n(2x/k−1)dx. The unmarked squared gain is ∥g∥²=binom(2m,m). Under exact zero moments ∫x^j u=0 for 0≤j≤D−1, the gain is reduced by
`∑_(n=0)^D (2n+1) I_n²/k`.
This follows from integration by parts and orthogonal projection in derivative coordinates. The resulting signed gain is attainable on one absolute-difference chart by perturbing a sufficiently large exponential baseline, so it also lower-bounds the universal nonlinear gain under the same constraints.

**Bound.** Put r=floor(k/20). Even after removing every derivative polynomial direction through D=m+2r (thus marking all the exact moments through degree m+2r−1), the fraction of squared gain removed from this chart is O(exp(−0.03k)). More generally r=o(k) gives a lost fraction exp(−(2−log 4)k+o(k)) for the cutoff D=m+2r. The upper scale follows from the bound below, and the first active coefficient gives the matching exponential rate. The universal nonlinear squared gain, divided by the unmarked one, therefore tends to 1 at the stated cutoff as well.

## Exact shifted diffusion formula

An integral over a cell is an average over an independent U[0,1] variable. Repeated integration of first differences gives
`I_n=(2/k)^m E[P_n^(m)(W)]`,
where W is the average of k independent U[−1,1] variables and P_n^(m) is the ordinary m-th derivative. This uses m finite differences plus the one initial cell integral. In particular I_n=0 for n<m, and I_(m+2j+1)=0 by parity. Direct evaluation of the first two nonzero terms gives
`I_m=(2/k)^m m! A_m,   I_(m+2)/I_m=−(2k−1)(k−1)/(6k).`
For the second relation, the ratio of the x^(n−2) coefficient to the leading coefficient of P_n is −n(n−1)/(2(2n−1)), and E W²=1/(3k). So the next active direction is polynomially more informative than the first, but still exponentially weak.

## Bounding the full stack

For n=m+2j, the ratio of the absolute x^(n−2a) coefficient of P_n to A_n is
`(n!)² (2n−2a)! / [(2n)! a!(n−a)!(n−2a)!] ≤ n^a/a!`
for 0≤a≤j: bound the two numerator factorial ratios by n^(3a), and each of the 2a factors taken from (2n)! below by n. The derivative factor after normalizing by m! is at most n^(2j−2a)/(2j−2a)!.

The moment generating series of U[−1,1] is coefficientwise bounded by exp(t²/6), since (2b+1)!≥6^b b!. Multiplication and rescaling preserve that inequality, so E W^(2b)/(2b)!≤(6k)^(−b)/b!. As A_n/A_m≤4^j, these facts give
`|I_(m+2j)/I_m| ≤ [4(n+n²/(6k))]^j/j!.`
For j≤k/20, n≤1.1k and the bracket is ≤6k. The sum of the removed squared projections, relative to the first, is at most 2(r+1)((6k)^r/r!)², as the displayed bound is increasing through r. The first relative loss is Θ(√k (4/e²)^k) by Stirling. Using r!≥(r/e)^r, the exponential loss rate is at most
`−(2−log 4)+0.1 log(120e) < −0.0349`
per site, so the polynomial prefactor is absorbed by the stated 0.03 exponent. If r=o(k), the correction to the exponent is o(k).

This is a loss-of-information theorem for smooth moments in equally spaced synthetic data. It does not apply unmodified to irregular prime ranks, give a Cramér-scale gap bound, or estimate the actual boundary values in Gilbreath.
