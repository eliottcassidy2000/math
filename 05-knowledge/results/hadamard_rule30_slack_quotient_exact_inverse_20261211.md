# The slack quotient can encode the entire hidden cap

This is a different read from [local polynomial phase reconstruction](https://github.com/eliottcassidy2000/math/blob/27084188af1a4db591f80f62426ed0d82bb1f051/05-knowledge/results/hadamard_rule30_phase_all_order_block_means_20261211.md). Rather than approximate the within-block distribution for a general smooth pmf, exploit the known family of uniform-lag sums. The **absolute** residual cap is a single integer. A coarse block report can recover it exactly and therefore reconstruct every phase probability.

Let \(S_r\) be the sum of \(r\ge1\) independent uniforms on \(1,\ldots,P\), \(P\ge2\), \(F(t)=\Pr(S_r\le t)\), and \(h\ge r\) the residual cap (subtract the already known lag sum from the original horizon). On fitting, define \(D=h-S_r\), observe only the law of \(\lfloor D/P\rfloor\), and regard \(h\) as unknown.

**Global exact inverse.** If \(J\ge1\), the last occupied block index \(J\) and its probability determine \(h\) uniquely. In fact \(h=r+PJ+v,\ 0\le v<P\), and the last block has mass
\[
m_J(h)=F(r+v)/F(h).
\]
As \(v\) increases within this block, this ratio is strictly increasing. For positive arguments in the support, \(F(t+1)/F(t)\) is nonincreasing: \(F\) is the convolution of \(r\) uniform masses and the nonnegative step \(1_{t\ge0}\), all log-concave sequences with interval support. For completeness, log-concavity with interval support is equivalent to nonnegative \(2\times2\) minors of the associated Toeplitz matrix (multiply successive ratio inequalities). Convolution corresponds to matrix multiplication, and the two-row Cauchy–Binet formula preserves those minors. Here sums can be truncated when applying the formula because the uniform factors have finite support. For \(0\le v<P\),
\[
F(r+v)=P^{-r}\binom{r+v}{r}
\]
by weak compositions; at \(v=P\) the right side is still an upper bound. Hence for \(v\le P-2\), the successive ratio at \(r+v\) strictly exceeds the ratio at \(r+v+1\), and therefore the ratio at \(h\). This is the claimed strict increase. At \(J=0\) the quotient is always zero, and those \(P\) different caps really are indistinguishable from quotient data. Once \(h\) is recovered, the exact pmf is \(f_r(h-d)/F(h)\) for \(d\ge0\).

**Stable inverse at CLT scale.** The preceding last-block measurement can be exponentially small, but one does not need it in the bulk. Let \(\mu=(P+1)/2\), \(L=\sqrt{r(P^2-1)/12}\), and suppose \(|h-r\mu|\le B L\). The **first block mass alone**,
\[
m_0(h)=1-\frac{F(h-P)}{F(h)},
\]
decreases at the following uniform adjacent-cap rate, as \(r\to\infty\):
\[
m_0(h)-m_0(h+1)=\frac{P}{L^2}\left[\lambda(x)(x+\lambda(x))+o_B(1)\right],
\qquad x=(h-r\mu)/L,\quad \lambda=\phi/\Phi .
\]
The profile is strictly positive on every compact interval: \(\phi(x)+x\Phi(x)=\int_{-\infty}^x (x-u)\phi(u)\,du>0\). An absolute read error smaller than a sufficiently small constant times \(1/(Pr)\) is therefore enough for exact determination of the integer. Equivalently, after normalizing the first block mass by \(\sqrt r\), order \(\log_2(P\sqrt r)\) binary digits suffice. This bit order is necessary for a uniform exact report over a fixed nondegenerate compact CLT range because that range contains \(\asymp_B P\sqrt r\) distinct caps. The decoder is binary search in the bulk range using the explicitly computable \(F\).

To derive the rate write \(f_r(t)=F(t)-F(t-1)\). The numerator of \(m_0(h)-m_0(h+1)\), after clearing \(F(h)F(h+1)\), is
\[
F(h)[f_r(h-P+1)-f_r(h+1)]+[F(h)-F(h-P)]f_r(h+1).
\]
Uniform Fourier inversion gives \(L f_r(t)=\phi((t-r\mu)/L)+o(1)\) and
\[
L^2[f_r(t+1)-f_r(t)]=\phi'((t-r\mu)/L)+o(1).
\]
For the second identity insert the multiplier \(e^{-iu/L}-1\) in the centered Fourier inversion at normalized frequency \(u\). After multiplying that factor by \(L\), the integrand converges to the Gaussian derivative integrand and is dominated on the central region by \(C|u|e^{-c u^2}\). Outside the central region, the characteristic function has a uniform gap for bounded \(u/\sqrt r\) separated from zero, and the explicit uniform geometric sum is \(O((1+|u|/\sqrt r)^{-1})\) on the whole lattice frequency interval. Integration of the \(r\)-th powers thus kills the tails even with the factor \(O(|u|)\). These bounds are uniform in \(P\). The CDF itself converges uniformly by the CLT; all \(P\) consecutive points run over normalized length \(P/L=O(r^{-1/2})\). Telescope the difference across \(P\) points and sum the masses over the first block, obtaining the formula above.

**Replay.** Integer convolution on \(2\le P\le14,\ 1\le r\le45\) checked 91,979 adjacent last-block comparisons with exact cross products. An additional 8,729 adjacent first-block comparisons with \(r\ge20\) and \(|x|<1\) were all strict; their scaled spacings \((L^2/P)(m_0(h)-m_0(h+1))\) ranged from 0.2167 to 0.4181 (outward rounding).

This is an exact model-based inverse, not a universal one-block decoder for arbitrary positive densities. The local reconstruction needs neighboring masses because it deliberately does not assume the source family.
