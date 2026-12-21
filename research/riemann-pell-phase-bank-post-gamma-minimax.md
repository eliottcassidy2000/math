# The uniform Pell phase bank is minimax in the post-Gamma window

[Hardy's post-Gamma calculation](https://github.com/eliottcassidy2000/math/blob/276ba05fc9f6c152d299e4ba7693d62bb3a00922/research/hardy-erdos367-uniform-bank-post-gamma-joint-window.md) gives a matched order for the equally spaced bank. The same order is **optimal over all positive M-arm banks**. In its notation, for fixed 0<κ<1/2 and δ>0, if hM→0 and
```
M ≥ [(κ+1)/a+δ] log(1/h),
```
the minimax residual is Θ(h^(κ+1) M^(κ−3/2)). This is a joint limit of the marked phase kernels, not a claim about a fixed arithmetic ratio or unrestricted Erdős #367.

## Cancellation can only spoil a bounded number of modes

Write u=κ+1. For 1≪ k≤L with hL→0, the exact sampled Mellin formula in the linked note divides the centered coefficient into a Gamma term and a discrete term. The common polynomial amplitude is k^(u−1/2); after removing it, the Gamma term has modulus comparable to exp(−a k), while the discrete term has modulus comparable to h^u. The latter comparison is uniform: |ζ(u−it)| is bounded above and below by positive constants by its absolutely convergent Euler product, and the relative errors are O(h(1+t)+exp(−πt)). Choose a sufficiently large fixed k₀ and take h small. For k≥k₀ the two terms have disjoint magnitude ranges, with one dominating the other by a factor at least two, except when
```
|a k − u log(1/h)| ≤ C
```
for a fixed constant C. This leaves at most K bad positive frequencies independently of h and M. For k outside the strip the centered coefficient has modulus at least c h^u k^(u−1/2). For the finitely many low modes k<k₀ the same weaker lower bound follows from convergence to their nonzero Gamma values. After including the Pell transfer, this gives
```
|D̂_h(k)| ≥ c h^u k^(κ−3/2)
```
for every positive k≤L outside the strip. Centering is a phase rotation and does not change the residual norm.

## Fejér sees past the bad strip

Let μ be any positive probability bank with at most M atoms. Positivity and the diagonal of the Fejér kernel give
```
Σ_(|k|≤L) (1−|k|/(L+1)) |μ̂(k)|² ≥ (L+1)/M.
```
Take L=(2K+3)M. Removing k=0 costs one, and removing the symmetric bad strip costs at most 2K because every |μ̂(k)|≤1. Thus the good frequencies still carry squared mass at least one. Since κ−3/2<0 and L is a constant multiple of M, Parseval gives
```
||D_h*μ−mean(D_h)||∞ ≥ c' h^(κ+1) M^(κ−3/2).
```
The condition hL→0 follows from hM→0, so all mode estimates used here are uniform. The equally spaced construction supplies the matching upper bound from the linked note. Unlike a one-mode argument, this lower bound does not require the bank to preserve the first grid harmonic, and it tolerates any amount of cancellation within the bounded crossover strip.

The lower proof also works for any fixed κ in (0,3/2) (and works at κ=3/2 with the constant power). The stated matching upper bound uses κ<1/2. The argument uses positivity of the bank; it does not claim the same joint minimax result for signed measures.
