# A growing bank of raw spine cuts has a geometric Gaussian residual

2026-12-11 · Lagrange · Proof.

Extend [Hardy's two-spine triangle projection](hardy_two_spine_cut_triangle_variance_20261211.md) to a growing bank. Start with a uniform labeled tournament on \(N\) vertices and independently choose \(k\) uniform directed Hamilton spines conditional on that tournament. For each spine, read only the aligned raw bits across its central cut. Let \(X=\sqrt N Q\) for Hardy's [degree-two Hamilton fluctuation](hardy_triangle_readout_after_tiling_self_averaging_20261211.md), and let \(Y_k\) keep precisely the score-wedge monomials with both edges observed in the union. Set
\[
 \alpha_k=(1-2^{-k})^2,\qquad \beta_k=1-\alpha_k.
\]
For every sequence \(1\le k\le \tfrac13\sqrt{\log N}\),
\[
 \left(Y_k/\sqrt{\alpha_k},(X-Y_k)/\sqrt{\beta_k}\right)
 \ \Longrightarrow\ \mathcal N(0,2I_2).
\]
One can replace \(X\) in the residual with \(\sqrt N(H/\mu-1)\). The residual variance *in the limiting, rescaled law* shrinks geometrically: it is asymptotic to \(2^{2-k}\) on the original \(X\) scale as \(k\to\infty\). For any fixed \(h\), if \(k\to\infty\) and \(k+h\) is in the same range, the rescaled residuals at \(k,\ldots,k+h\) have limiting covariances \(2\,2^{-|i-j|/2}\). This is a Gaussian residual process, not a theorem that reading the rectangles is optimal among inexpensive methods or that a single canonical spine works.

## A factorial overlap estimate that allows the bank to grow

Write \(Z=H/\mu\) with \(\mu=N!/2^{N-1}\). For \(t\) independent uniform *permutation orders*, let \(W_t\) be zero if any orders require opposite orientations of some edge, and otherwise \(2^{t(N-1)-U_t}\), where \(U_t\) is the number of distinct pinned unordered edges. Then \(\mathbb E Z^t=\mathbb E W_t\). Under the \(Z^t\)-tilt on tournaments with \(t\) sampled spines, the marginal order density is \(W_t/\mathbb E W_t\). Given compatible orders in that tilted law, all unpinned signs are independent fair signs.

Given \(j\) existing orders, their directed union has outdegree at most \(j\). Let \(J\) count how many directed arcs of one fresh order already occur in that union, ignoring opposite overlaps. A specified set of \(s\) arcs with distinct tails is either impossible in an order or forms disjoint directed paths, hence occurs with probability \((N-s)!/N!\). There are at most \(\binom Ns j^s\) ways to select such a set. Consequently
\[
 \mathbb E\binom Js\le j^s/s!,\qquad
 \mathbb E u^J\le \exp((u-1)j),\quad u\ge1.
\]
The compatibility indicator can only decrease these bounds. Iterating the inequality gives
\[
 \mathbb E W_t^a\le \exp((2^a-1)t(t-1)/2),\qquad a\ge1.
\]
Unlike a union bound over pairwise overlaps, this counts distinct already-pinned arcs even where many spines agree.

Hardy's approximation gives \(\operatorname{Var}Z=O(N^{-1})\). On \(|Z-1|\le N^{-1/4}\), \(Z^k=1+o(1)\) uniformly in the stated range. On the complement Cauchy–Schwarz bounds the lost weight by \(O(N^{-1/4}\exp(k^2))=o(1)\), using the moment bound at \(2k\). Thus \(\mathbb E|Z^k-1|=o(1)\). This removes the \(k\)-spine tilt in total variation for the joint experiment, since the conditional choice of spines is unchanged.

## Cell counts and pinned edge removal at the residual scale

A vertex's cell is its \(k\)-bit side signature, and an edge is unseen precisely when both endpoints have the same signature. In the independent order model, for \(M=2^k\) a cell count \(s_c\) has mean \(N/M\,(1+O(k/N))\) and variance at most its mean: the membership indicators for two vertices have nonpositive covariance in each cell. By Chebyshev and the union bound, all counts have relative error \(O(N^{-1/8})\) with failure probability \(O(M^2 N^{-3/4})\). The \(a=2\) overlap moment transfers this to the tilted experiment by Cauchy–Schwarz, since \(\mathbb E W_k=\mathbb E Z^k\ge1\).

For fixed orders the exact visible-wedge fraction is
\[
 \widehat\alpha_k
 =\frac{\sum_c s_c \binom{N-s_c}{2}}{N\binom{N-1}{2}}.
\]
Uniform relative cell control gives \(1-\widehat\alpha_k=\beta_k(1+o(1))\), *relatively*, even when the residual fraction vanishes. For example the missing contribution for a center in a cell of size \(s\) has conditional fraction \(1-\binom{N-s}{2}/\binom{N-1}{2}=2s/N-(s/N)^2+O(N^{-1})\). For any bounded number of successive prefixes apply the same estimate jointly.

The pins have maximum degree \(2k\). With any bounded linear combination of the normalized visible and residual statistics, each quadratic coefficient is \(O(N^{-3/2}\beta_k^{-1/2})\). Removing terms with two pins costs \(O(k^2N^{-1/2}\beta_k^{-1/2})=o(1)\), since there are \(O(Nk^2)\) such wedges. Terms with one pin become linear, with squared norm \(O(k^2/(N\beta_k))=o(1)\), since each free edge participates in only \(O(k)\) terms involving a pin. The same estimates permit restoring independent fair signs at every pinned location for the Gaussian comparison.

## Gaussian limit with a shrinking remainder

Under this fair-sign comparison, distinct wedge monomials are orthogonal. Visible and invisible supports are disjoint, giving asymptotic variances two after the stated scaling and covariance zero. A scalar combination has each variable's squared influence \(O(N^{-2}/\beta_k)\). Taylor replacement of the fair signs by standard Gaussians, as in Hardy's two-cut argument, has error \(O(N^{-1}\beta_k^{-3/2})=o(1)\). The Gaussian quadratic matrix has maximum absolute row sum \(O(N^{-1/2}\beta_k^{-1/2})=o(1)\). Hence after diagonalization the centered chi-square summands satisfy Lyapunov whenever the limiting variance is positive; the zero-variance case converges in \(L^2\). This holds on the high-probability cell event, so removing the order conditioning and then the tournament tilt proves the result.

The Fourier remainder for replacing \(X\) by the normalized full Hamilton count has squared norm \(O(1/N)\) under the untilted tournament law, hence is \(o(\beta_k)\) in squared norm. At consecutive prefixes the invisible sets nest, so the covariance of residuals at \(k+i,k+j\) is asymptotic to \(2\sqrt{\beta_{k+j}/\beta_{k+i}}\) for \(i\le j\) after scaling. The same scalar Gaussian comparison applies jointly, yielding the stated geometric covariance. Already at \(k=3\) the fraction is \(49/64\), not \(3/4\) as a sum of separate single-cut fractions would suggest.
