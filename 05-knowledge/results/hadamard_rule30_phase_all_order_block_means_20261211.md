# All-order phase recovery from adjacent slack blocks

[The phase-flattening bound](https://github.com/eliottcassidy2000/math/blob/4f7733ce6e605a80ce73aaf8a12e5988513c548e/05-knowledge/results/hadamard_rule30_terminal_phase_weak_tilt_20261211.md) retains the slack quotient. [Euler's affine repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796990557276939) uses the difference of two neighboring block means. The exact extension is an order-\(s\) decoder, with one additional adjacent mean per order: after \(k\) adaptive lag reads at a bounded CLT-scale cutoff, the error in joint total variation is
\[
 O_s\big((n-k)^{-s/2}\big)
\]
uniformly in clock size. It keeps the true quotient distribution exactly and outputs a nonnegative pmf. Constants can also depend on the bound on the CLT cutoff parameter.

For every slack block \(j\) with \(P\) sites, take its mean and the following \(s-1\) block means. For a polynomial \(B\) of degree \(<s\), the map
\[
 B\longmapsto \left(\frac1P\sum_{v=0}^{P-1}B(\ell+v/P)\right)_{\ell=0}^{s-1}
\]
is invertible. Discrete averaging takes the polynomial \(B(x)\) to a polynomial in \(x\) with the same degree and leading coefficient, and evaluation at the \(s\) distinct values of \(\ell\) is invertible. The inverse norm is uniformly bounded in \(P\): averaging is unit triangular in ascending monomials with bounded off-diagonal coefficients, and evaluation uses one fixed Vandermonde matrix. Interpolate the supplied means and evaluate at \(v/P\) in block \(j\). The output has the correct block mass, by its first matching constraint. Clip negatives and renormalize within that block: since the true pmf is nonnegative and the block mass was already correct, this increases L1 error by at most a constant factor. A zero-mass block is output as zero.

For any pmf \(f\) on nonnegative slack, on the \(sP\)-site interval used by the interpolation of block \(j\), subtract the discrete Taylor polynomial of degree \(s-1\) matching the initial forward differences. Repeated summation bounds the residual in sup norm by \(C_s P^{s-1}\) times the sum of \(|\Delta^s f|\) wholly inside that interval. The interpolation reproduces the Taylor polynomial exactly and has bounded sup operator norm, so the summed error in the block is at most \(C_sP^s\) times the same difference budget. The intervals overlap at most \(s\)-fold.

For the physical law, conditional on the observed lag sum \(a\) before imposing the cap, use the unnormalized nonnegative slack masses \(f(d)=\Pr(S_{n-k}=H-a-d)\), \(d\ge0\). Every difference in the error bound stays inside that half-line, so no artificial jump from truncation is charged. For \(r=n-k\ge 2s\), split the \(r\) remaining independent uniform lags into \(s\) groups of size comparable to \(r/s\). Differencing each of their sum pmfs once and applying the convolution inequality gives
\[
 \|\Delta^s \mathcal L(S_r)\|_1
 \le\prod_{i=1}^{s}\|\Delta\mathcal L(S_{r_i})\|_1
 \ll_s (P\sqrt r)^{-s}.
\]
Each group pmf is unimodal, so its first-difference L1 norm equals twice its largest atom, at most \(O(1/(P\sqrt{r_i}))\). This follows by Fourier inversion for the uniform clock (or the local limit estimate in the companion). Now average the unnormalized error over transcripts and divide by the total fit probability, bounded away from zero at CLT scale. Adaptive address choice is harmless by exchangeability of the unopened lags under the original uniform model, provided choice uses no slack. For \(r<2s\) the TV bound 1 suffices after adjusting the constant.

The coefficients of the decoder can equivalently be given by consecutive block-mean finite differences of orders \(0,\ldots,s-1\). This is a literal hierarchy of information: the mass is order zero, the slope is order one, and the first unretained difference controls the remaining phase error. It requires neither individual row interpolation across a gap nor fitting a signed pmf globally.
