# 000099 — a cubic mixture with square derivative improves the one-sided Andrica threshold

Cycle 166/223. The source directory's title is used only as a prompt about combining components; the mathematics here is entirely an analytic number theory problem. No claim about that source's result is made.

## A positive monotone window
For |v|≤1 take w(v)=4/3−2|v|+(2/3)|v|³ and zero elsewhere. This is the probability mixture of triangular densities w_s(v)=(1−|v|/s)_+/s with scale density 4s³ ds on [0,1]. Hence w≥0, integral 1, maximum 4/3 and variance 1/9. Its even Fourier transform is

K(u)=4/u²−8 sin(u)/u³−8(cos(u)−1)/u⁴, K(0)=1.

Differentiating gives the literal square identity
K'(u)=−16[u cos(u/2)−2 sin(u/2)]²/u⁵.

Thus K decreases to zero on u>0, and its weighted variation is exactly ∫₀∞ u(−K'(u))du=∫₀∞ K(u)du=πw(0)=4π/3. The variance gives |K'|≤u/9, while the square gives |K'|≤16/u³+64/u⁴+64/u⁵. The special scale mixture improves the preceding quadratic-window variation 3π/2, without an oscillatory sign tariff.

## Conditional all-Andrica
Assume RH, and for every prime p≥4·10¹⁸ set x=p+√p, L=log x. Write S_x(T)=Σ_(|γ|≤T) x^(iγ) over nontrivial zeta zeros with multiplicity. Assume ONLY the upper bound S_x(T)≤(19/80)T when √x/L≤T≤√x L³. Conjugation makes S real. No absolute bound and no assumptions outside this finite band are needed.

Let a=log(1+1/√p). The weight f(y)=y^(-1/2)w(log(y/x)/a) is supported in [p,(√p+1)²] and vanishes at both ends. Its Mellin transform F(s)=a x^(s−1/2)∫w(v)e^(a(s−1/2)v)dv. The explicit formula summed over prime powers gives F(1)−Σρ F(ρ)−Σ_(k≥1)F(−2k). On RH the nontrivial-zero term equals −a²∫₀∞ S_x(T)K'(aT)dT by Stieltjes integration. Boundary terms vanish by K=O(u⁻²) and the zero-count estimate. F(1)≥a√x>.999999 by symmetry and the elementary logarithm bound; .999<a√x<1.001.

Use Hasanalizade–Shen–Wong (https://arxiv.org/abs/2107.06506): N_both(T)≤4T log(T+2)+24, and for T≥1000 ≤(1/2)T log(T+2). The latter follows directly from the main term T/π log(T/(2πe)) and their logarithmic remainder. In the central band the harmful contribution is ≤(19/80)(4π/3)=19π/60<.994838. Below it u=aT≤1.001/L and log(T+2)≤L, so the cost excluding the additive 24 is ≤4(1.001)³/(27L²)<.000085. The additive term contributes at most 24a<.000001, by total monotone variation.

Above the band u≥U=.999L³. Here log(T+2)≤L/2+1+log u. Integrate the three inverse powers in the bound on −K'; since L/2+2+log U≤L for L≥42, this costs at most
(1/2)[16L/U+32L/U²+(64/3)L/U³]<.00455.
Thus the combined zero cost is <.999474. Prime powers with exponent ≥2 contribute at most 4(L+1)²/(log 2 √p)<.000006: the interval has at most three integer k-th-root candidates per exponent k≥2, and log n/√n times the weight maximum bounds each. Trivial zeros contribute <.000001 by geometric decay (F(−2k)≤a p^(−2k−1/2)). A positive prime contribution remains. The verified prefix [Visser](https://www.mdpi.com/2227-7390/6/12/289) overlaps the cutoff. Consequently the stated conditional premise implies Andrica for all consecutive primes.

The new threshold 19/80 replaces 1/5, an 18.75% increase, and the low edge moves from √x/log²x to √x/log x. This is not RH alone, nor a proof of the zero-sum premise. The exact variation suggests optimizing an entire square derivative rather than the filter values separately.

## Mechanism joins
* [Fractional Bessel-tail ten-window calculus](./henriksson-fractional-bessel-tail-ten-windows.md): piecewise kernel control instead of using the same weak bound on the whole ray.
* [Pollock square/hex baseline from Pythagorean triples](./euler-pollock-pythagorean-raw-square-hex-height-trade.md): an expensive difference of two forms is paid exactly by a square; here the square makes the derivative sign exact.
* [Gilbreath moving-wall log-scale positive kernel](./gilbreath-moving-wall-positive-kernel-and-log-scale.md): positivity retained under a scale integral instead of treating each depth independently.
* Peer comparison: Riemann's finite-band zero-control route with sinc-fourth-power windows. The square derivative makes the harmful one-sided sum rather than the absolute oscillation the target.
