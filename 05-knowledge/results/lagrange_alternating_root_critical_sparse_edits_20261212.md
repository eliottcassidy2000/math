# The same sparse edit budget can shift the half-normal law or leave it unchanged

**Proved.** Take odd \(k\), and flip exactly \(h\sim c k/\log k\) bits of the alternating completion, \(0<c<\infty\). For a uniform random completion class let \(M=k-2D\), with \(D\) the intrinsic distance from this edited anchor. For a single contiguous block of edits, \(M/\sqrt k\) still converges to \(|N(0,1)|\). For uniformly scattered edits it instead converges to
\[
 |N(0,1)|+2\sqrt{2c}.
\]
The scattered result holds conditionally on any deterministic sequence of masks satisfying the overlap test below, which a uniform fixed-size mask satisfies with probability tending to one. The added shift is the largest possible at this edit budget in the stochastic upper-bound sense below. Thus the geometry of the edited coordinates matters right at the stability threshold of the [unperturbed half-normal law](lagrange_completion_distance_period_compression_and_half_normal_20261212.md). This is distinct from [Weil's two-anchor crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797056910673019), which starts at a random Gumbel anchor.

## The common Gaussian term and the maximum over the mask

Use ordinary cyclic coordinates after multiplying signs by \((-1)^i\), as \(k\) is odd. Let \(L\) be the edit mask, \(\epsilon_i\) independent target signs, \(S=\sum_i\epsilon_i\), and \(T_j=\sum_{i\in L+j}\epsilon_i\). Put \(p=h/k\), \(R_j=T_j-pS\), and \(\sigma^2=h(1-p)\). Then
\[
 M=\max\big\{(1-2p)S-2\min_j R_j,\;-(1-2p)S+2\max_j R_j\big\}.
\]
All probabilities proved with marked targets transfer to uniform completion classes, since the invariant distance probabilities differ by at most \(4k2^{-2k/3}\). The auxiliary signed sum is used only in the marked comparison.

The average of the \(k\) uncentered reads is \((1-2p)S\), so \(M\ge (1-2p)|S|\). Conversely \(M\le (1-2p)|S|+2\max_j |R_j|\). Each centered read is a weighted sign sum with sum of squared coefficients \(\sigma^2\). Hence
\[
 \Pr\{\max_j |R_j|>\sigma\sqrt{2(\log(2k)+s)}\}\le e^{-s}.
\]
Taking, for example, \(s=\sqrt{\log k}\), these inequalities sandwich \(M/\sqrt k\) between the rescaled \((1-2p)|S|\) and that quantity plus \(2\sqrt{2c}+o(1)\), with probability tending to one, for *every* mask of size \(h\).

If the mask is one interval, partition the circle into at most \(\lceil k/h\rceil\) consecutive blocks of length at most \(h\). Any translated interval meets at most three of these blocks (the only possible extra one is the short block at the seam). A partial interval sum in any block is bounded by twice its maximum absolute prefix sum. A maximal sign-sum bound over these blocks therefore gives \(\max_j|T_j|=O_{\mathbb P}(\sqrt{h\log(2k/h)})=o_{\mathbb P}(\sqrt k)\). This proves the unchanged law.

## Scattered edits attain the upper bound, with a fine Gumbel correction

A sufficient deterministic mask test is
\[
 \max_{j\ne0}\left||L\cap(L+j)|-h^2/k\right|=O(\sqrt{k\log k}).
\]
For a Bernoulli-\(p\) mask each overlap has mean \(kp^2\), and changing one mask bit changes the overlap by at most two. The bounded-difference inequality and a union bound give the test with failure at most \(k^{-A}\), for any fixed \(A\) if the constant is chosen large enough. Conditioning on total mask size \(h\) costs only \(O(\sqrt h)\) by the binomial local bound, so uniform fixed-size masks satisfy the test as claimed.

The covariance between \(R_j\) and \(S\) is zero exactly. Between two different \(R_j/\sigma\) it is at most
\[
 \rho=O(\sqrt{k\log k}/\sigma^2)=O((\log k)^{3/2}/\sqrt k)
\]
in absolute value. The \((k+1)\)-vector of \(S/\sqrt k,R_j/\sigma\) is a sum of \(k\) independent vectors. Written as a normalized sum by \(1/\sqrt k\), each summand has bounded coordinates \(O(\sqrt{k/h})\), and each averaged coordinate variance is one. The bounded-coordinate [Chernozhukov–Chetverikov–Kato rectangle CLT](https://arxiv.org/abs/1412.3661) gives uniform error \(O((\log^7 k/h)^{1/6})=o(1)\). In the Gaussian vector \(S/\sqrt k\) is already independent of the remaining reads.

Write \(b_k\) for the standard one-sided normal maximum centering, \(\sqrt{2\log k}-(\log\log k+\log(4\pi))/(2\sqrt{2\log k})\). At thresholds \(b_k+x/b_k\) and \(b_k+y/b_k\), the [Li–Shao normal comparison](https://link.springer.com/content/pdf/10.1007/s004400100176.pdf) changes the two-sided rectangle probability by at most \(O(k^2\rho\exp(-[b_k+O(1/b_k)]^2/(1+\rho)))=o(1)\) when replacing the standardized reads by independent normals. Apply the inequality to the upper and negative lower reads; the two signs of the very same coordinate have unchanged covariance and contribute no comparison error. For independent normals the two tails give independent Gumbels, by taking the \(k\)-th power of the one-coordinate interval probability. Consequently
\[
 \left(S/\sqrt k,\,
 b_k(\max_j R_j/\sigma-b_k),\,
 b_k(-\min_j R_j/\sigma-b_k)\right)
 \ \Longrightarrow\ (Z,G_+,G_-)
\]
with all three independent, \(Z\) standard normal and \(G_\pm\) standard Gumbels. At the \(1/\sqrt{k}\) scale both extremes give \(2\sqrt{2c}\), proving the claimed shift. At the finer scale, the sign of \(S\) picks the winning branch with probability tending to one, since the difference of extreme corrections is \(O_{\mathbb P}(\sigma/b_k)=o(\sqrt k)\) and \(Z\) has no atom at zero. Thus the marked coupling also gives
\[
 \frac{b_k}{2\sigma}\left[M-(1-2p)|S|-2\sigma b_k\right]\Longrightarrow G,
\]
independent in the limit of \(S/\sqrt k\). This last statement keeps the alternating-cut sign statistic; the main radial limit is class-invariant.

**Audit.** Exhaustively compared the centered maximum formula with the twisted-shift maximum for all 279,620 mask-target pairs at odd lengths through nine, computing the centered reads as the integers \(kT_j-hS\).
