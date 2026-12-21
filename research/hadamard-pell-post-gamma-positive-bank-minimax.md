# Positive marked Pell phase banks are minimax beyond the Gamma window

The [sampled Mellin calculation](https://github.com/eliottcassidy2000/math/blob/276ba05fc9f6c152d299e4ba7693d62bb3a00922/research/hardy-erdos367-uniform-bank-post-gamma-joint-window.md) gives an exact post-Gamma order for the equally spaced bank. The **same order is minimax over all positive M-arm banks**, not just equally spaced ones.

Fix the phase base B>1, tube power 0<κ<1/2, a=π²/log B, and h=−log r. Assume M→∞, hM→0 and M≥((κ+1)/a+δ)log(1/h) for fixed δ>0. Then
```
inf_(positive M-arm banks μ) ||D_h*μ − mean(D_h)||∞
  = Θ(h^(κ+1) M^(κ−3/2)).
```
Here D_h is the limiting marked quota prefactor, with its shape and probability normalization as in the cited calculation. This does not address signed banks or the unrestricted Erdős #367 bound.

## The possibly cancelled band has bounded width, not logarithmic width

Put u=κ+1, k_0=(u/a)log(1/h). At mode k≥1 the two terms in the centered discrete phase transform are the Gamma term and the Poisson-sampling term. By vertical-line Stirling and the exact Poisson formula their magnitudes are respectively comparable to
```
k^(κ+1/2) exp(−ak),      h^u k^(κ+1/2).
```
The second comparison holds uniformly for k→∞ and hk→0, because its factor is ζ(u−it)+O(h(1+t))+O(exp(−πt)), with t=2πk/log B, and the Euler product gives 1/ζ(u)≤|ζ(u−it)|≤ζ(u). The bounded small k's use the nonzero Gamma term and an O(h^u) bound on the other contribution. These estimates, including the complex factors, are those in the uniform-bank proof; no zero estimate is used inside the critical strip.

The ratio of the two magnitudes is therefore bounded above and below by constant multiples of exp(−a(k−k_0)). Take a fixed C so large that the greater term dominates by a factor at least two whenever |k−k_0|>C. Only the **bounded number J≤2C+2** of positive integers in that band can have serious cancellation. Consequently for all 1≤k≤L with hk→0 outside the band, after including the base transfer |K̂(k)|≈k^−2,
```
|D̂_h(k)| ≥ c h^u k^(κ−3/2) ≥ c h^u L^(κ−3/2).
```
Centering the phase changes only the unit complex phase, not these magnitudes.

## A positive bank cannot put all its low-band energy in those cancelled modes

Take L=ceil((2J+3)M), so hL→0. The positive M-arm probability bank has squared atomic mass at least 1/M. As in the [post-convolution Fejér argument](https://github.com/eliottcassidy2000/math/blob/1d3c1875ba99e370c5c054c6e74e7fc7b8642e1f/research/hadamard-pell-positive-phase-banks-all-deficit-ratios.md), the sum
```
sum_(|k|≤L) (1−|k|/(L+1)) |μ̂(k)|²
```
is at least (L+1)/M. This time apply it to μ itself. Delete the zero mode and both signs of the at most J cancelled modes. Their combined contribution is at most 1+2J, since positivity gives |μ̂(k)|≤1. Thus a positive constant of Fourier energy remains in the good modes. Parseval and the preceding lower transfer bound give Ω(h^u M^(κ−3/2)) in sup norm. The equally spaced construction of the cited paper gives the matching upper bound when κ<1/2, completing the minimax proof.

The lower bound from the same bounded-band deletion does not need κ<1/2; for any fixed 0<κ<3/2 it remains Ω(h^(κ+1) M^(κ−3/2)) whenever hM→0 (and the transfer is normalized as above). For κ≥1/2 the available uniform upper need not match it. The point is to budget the *number of potentially singular frequency slots*, rather than assuming an individual Fourier multiplier survives or discarding the whole interval up to the Gamma cutoff.
