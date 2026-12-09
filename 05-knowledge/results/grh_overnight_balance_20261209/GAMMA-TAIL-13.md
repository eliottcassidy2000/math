# 07:10 UTC pass: direct cubic Weil positivity through log 13

**Proved, without using any GRH for the proof in this note.** Let \(A(s)=\zeta_{\mathbf Q(\sqrt[3]2)}(s)/\zeta(s)\) be the entire \(S_3\) standard factor from the [kickoff](README.md). For every smooth real or complex test \(f\) supported in an interval of length at most \(\log 13\), its intrinsic Weil form satisfies
\[
 Q_A(f)\ \ge\ \frac1{100}\|f\|_2^2 .
\]
This advances the previous [log-nine comparison wall](JOINT-CLOCKS.md) and its [tiny explicit right-neighborhood](PROTECT-SLACK.md). No reference Dirichlet zero data or continuum extrapolation from samples is used. [Outward integer replay](GAMMA-TAIL-13.js) certifies the small matrix; the following proof pays for the entire orthogonal complement rather than presuming Galerkin convergence. For comparison see [Suzuki's localized Weil operator for zeta](https://arxiv.org/abs/2606.09096).

## 1. Gamma as a monotone sum of exponential kernels

Use zero extension from the time interval and write \(C_f(u)=\Re\int f(t+u)\overline{f(t)}\,dt\). In the normalization of the kickoff, the archimedean form is
\[
 c_0\|f\|^2+
  \int_0^\infty \frac{e^{-u/2}}{1-e^{-u}}\big(\|f\|^2-C_f(u)\big)\,du,
 \qquad c_0=\tfrac12\log108-\log(2\pi)-\gamma-2\log2.
\]
This follows from the digamma difference identity at \(1/2+i\tau\), or directly from the explicit formula. Each increment is nonnegative because \(|C_f(u)|\le\|f\|^2\). Thus keeping just the first \(M\) rates \(a_j=j+1/2\) gives a true lower form with diagonal
\[
 D_M=c_0+\sum_{j=0}^{M-1}\frac1{a_j}
\]
and the subtracted PSD convolution \(K_M(t,t')=\tfrac12\sum_{j<M}\exp(-a_j|t-t'|)\). Its full-line Fourier multipliers are \(\sum a_j/(a_j^2+\tau^2)\). There is no arithmetic or numerical tail hidden in dropping the remaining positive archimedean increments.

At aperture \(L=\log13\), the only active nonzero Euler coefficient of \(A\) is the trace \(-1\) at \(7\). Primes \(2,3\) are totally ramified, \(5,11\) have a unique cube root of 2 and hence transposition trace zero, \(7\) has no root, and Euler rows at \(13\) itself are inactive because the endpoint autocorrelation vanishes. In particular there is no missing \(4,8,9\) row. Put \(u=\log7,\ c=u/\sqrt7\), and let \(T_u=(S_u+S_u^*)/2\) for the truncated translation. We have
\[
 Q_A(f)\ge D_M\|f\|^2-\langle f,K_Mf\rangle+c\langle f,T_uf\rangle.
\]

## 2. A mesh that preserves the signed prime shift exactly

Let \(d=L-u\). Partition \([0,d]\) into 20 equal cells, \([d,u]\) into 32 equal cells, and \([u,L]\) into the translates by \(u\) of the first 20 cells. All lengths are below \(h=0.042\). Let \(P\) be orthogonal projection onto cell constants. The shift \(T_u\) swaps the two edge strips with weight \(1/2\) and vanishes on the middle. Therefore it commutes with \(P\) exactly. Merely rounding \(\log7\) on a uniform mesh would not have this property.

For \(g=(I-P)f\) define its primitive separately in each cell with zero endpoint values. The joined primitive \(G\) has distributional derivative \(g\), vanishes off the interval, and satisfies \(\|G\|\le(h/\pi)\|g\|\) by Dirichlet Poincaré on each cell. The Fourier formula above gives
\[
 \langle g,K_M g\rangle
 \le \sum_{j<M}a_j\,\|G\|^2
 =\frac{M^2}{2}\|G\|^2.
\]
Since \(K_M\) is PSD, Cauchy–Schwarz in its form implies, for \(\eta>0\),
\[
 \langle f,K_M f\rangle\le
 (1+\eta)\langle Pf,K_M Pf\rangle
 +(1+\eta^{-1})\frac{M^2h^2}{2\pi^2}\,\|g\|^2.
\]
Use \(M=6,\ \eta=1/250,\ D_6>2.295\). On \(g\), even the worst sign of the prime term costs only \(c/2\). The certified leftover there exceeds 1, much stronger than the target \(0.01\). All cross terms except those already paid by the displayed Cauchy inequality vanish.

## 3. Exact finite certification

On the cell constants use unnormalized basis \(1_{I_i}\) with masses \(h_i\). The coefficient matrix to certify is
\[
 (2.295-0.01)\operatorname{diag}(h_i)
 +\frac c2\sum_{\text{paired }i,j} h_i(E_{ij}+E_{ji})
 -(1+\eta)\iint_{I_i\times I_j}K_6(t,t')\,dt\,dt'.
\]
For rate \(a>0\), the corresponding half-exponential integral on a single cell of width \(h\) is \((ah-(1-e^{-ah}))/a^2\). Between two disjoint cells of widths \(h,k\) and intervening gap \(z\) it is \(e^{-az}(1-e^{-ah})(1-e^{-ak})/(2a^2)\). Each expression is enclosed in a rational interval by outward-scaled integer arithmetic. The scale \(10^{45}\) bounds rounding at every operation; logarithms use the atanh series with a geometric tail, exponentials use a positive Taylor series with a rigorous tail before reciprocation, and the conductor diagonal uses \(\gamma<H_{1000}-\log1000<0.57772\) and \(\pi<22/7\). The bracket for \(\sqrt7\) is checked by integer squaring. Interval \(LDL^{\mathsf T}\) gives 72 strictly positive pivot intervals. The replay uses no uncertified float for a sign decision. This proves the estimate for the low component and hence for every \(f\) on \([0,L]\). Shorter intervals inherit it by zero extension and translation.

## Consequence and next barrier

The limiting archimedean term supplies the global-coupling slack that the signed conductor-only comparison missed, and the coarse-mesh error is paid by an actual logarithmic derivative primitive on the zero-cell-mean complement, not a claimed band limit. At apertures beyond \(\log13\), the incoming shift at \(13\) has trace \(-1\), and a partition matched only at \(7\) no longer automatically reduces the full prime operator. The separate [general finite-certificate note](SIGNED-RESOLVENT.md) gives an alternative that uses bounded signed transport and a resolvent instead of such commutation. None of these bounded-width estimates proves that the form stays positive at arbitrary width.
