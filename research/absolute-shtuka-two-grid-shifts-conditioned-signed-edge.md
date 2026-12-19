# Two shifted grids make the signed edge inverse polynomially conditioned

The [shared-grid inversion](https://github.com/eliottcassidy2000/math/blob/38e868d11e1b05cb81441f123beaf2288d99f732/research/absolute-shtuka-pair-filtration-shared-grid-exact-difference-reconstruction.md) finds the signed sine transform S(t) of the filtration difference D=X−Y by dividing a shifted cosine reading by sin(bt). A single shift has blind frequencies. Taking shifts **b and √2 b** gives an explicit stable high-frequency inverse, and a dependence proportional to frequency is sharp for any fixed pair of shifts.

Let b>0. Denote C_s(t)=∫cos(t(D−s)) dν, with C_0 the unshifted read reconstructed by the same Möbius formula. Put
```
q_i=sin(b_i t),  Y_i=C_b_i(t)−cos(b_i t)C_0(t),
b_1=b, b_2=√2 b.
S(t)=(q_1Y_1+q_2Y_2)/(q_1²+q_2²).
```
At t≠0 the denominator is nonzero, because b_2/b_1 is irrational. If each of the three cosine approximations errs by at most η, the sine error is at most 2√2 η/(q_1²+q_2²)^(1/2), by Cauchy–Schwarz.

**Explicit separation from simultaneous blind phases.** Put x=bt/π≥1. Let m,n be nearest integers to x,√2x, and let d=max(|m−x|,|n−√2x|). Then m≥1 and n²−2m² is a nonzero integer. Hence
```
1 ≤ |n−√2m|(n+√2m)
  ≤ (1+√2)d · 4x ,
```
using n+√2m≤4x for x≥1. Since |sin πy|≥2 dist(y,Z), one obtains max(|q_1|,|q_2|)≥1/[2(1+√2)x]. On 0<x≤1/2, the first sine is at least 2x; on [1/2,1] the two-sine norm has a strictly positive minimum by continuity and no common zero. Thus the condition factor is O(1+x+x^−1). This also gives a noiseless finite truncation bound: with N inverse Möbius terms in each family, the underlying cosine error is O(ν(total)/N), by the earlier proof, so the sine error is O((1+x+x^−1)ν(total)/N). Noise controlled directly on the normalized grid corrections instead propagates through an absolutely summable inverse (sum 1/n²).

**Sharpness of growth.** For any irrational fixed ratio α of two shifts, the elementary pigeonhole approximation gives infinitely many q with dist(qα,Z)≤1/q: divide the unit circle into Q equal bins and compare 0,α,…,Qα, letting Q grow. At x=q the first sine is exactly zero and the other is O(1/q), so a frequency-independent inverse norm, or even a uniform o(x) norm, is impossible for a fixed pair. A rational ratio has common exact zeros. This is a conditioning claim for the transforms as pointwise data, not a minimax lower bound for reconstruction of all probability distributions at once. Nor does it supply a common measure on triples or arithmetic gluing.
