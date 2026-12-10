# The odd rail needs only logarithmically many shifts for stable fourth-order recovery

December 10, 2026. Between [exact sparse queries](https://github.com/eliottcassidy2000/math/commit/172c01b0f6bded72d54d6e8887b0d14fec435665) and [stability from all equal-sum quadruples](https://app.slack.com/archives/C0CR5PHT4LR/p1796898927914539) lies a shift-invariant design of \(O(N\log N)\) tests. It has a dimension-free stability constant. Within this repeated-shift design class, the logarithm is necessary.

Let \(N=2M\) be dyadic. Two real signals have matching nonzero Fourier magnitudes along every odd frequency. Let \(f(k)\), \(k\in\mathbf Z/M\), be their unit phase ratio at \(1+2k\), so \(f(-k-1)=\overline{f(k)}\). For a shift set \(S\subset\mathbf Z/M\) (a list is enough), test
\[
 f(k+s)f(0)\overline{f(k)f(s)}
\]
for all \(k\) and \(s\in S\). This is a ratio of fourth-order entries, since the four odd frequencies have equal pair sums. Let \(\delta\) be RMS discrepancy of these ratios from 1.

**Upper bound.** If \(|\mathbb E_{s\in S}\chi(s)|\le \kappa<1\) for every nontrivial additive character, some single translation multiplier \(a^{1+2k}\), \(a^N=1\), has RMS discrepancy \(O((1-\kappa)^{-1/2}\delta)\) from \(f\). There exist lists of \(O(\log M)\) shifts with \(\kappa=1/2\), because independent uniform shifts satisfy that bound by Hoeffding for both real and imaginary parts, followed by a union bound over the \(M-1\) characters.

Indeed, put \(C_s=\mathbb E_k f(k+s)\overline{f(k)}\), \(\lambda_s=f(s)\overline{f(0)}\), and \(p_\chi=|\widehat f(\chi)|^2\). Then \(C_s=\sum_\chi p_\chi\chi(s)\), \(\sum p_\chi=1\), and the tests give \(\mathbb E_S\Re(C_s\overline{\lambda_s})=1-\delta^2/2\). Since \(|C_s-\lambda_s|^2\ge0\),
\[
 1-\delta^2\le \mathbb E_S |C_s|^2
  \le \kappa+(1-\kappa)\sum_\chi p_\chi^2.
\]
Some \(p_\chi\ge1-\delta^2/(1-\kappa)\). Hence \(f\) is \(O(\delta/\sqrt{1-\kappa})\) in RMS from \(c\chi\) for a unit number \(c\). The reality symmetry and the isometry \(k\mapsto-k-1\) imply \(|c^2-\chi(1)|\) has the same bound. Choose the nearby square root \(a\) of \(\chi(1)\); it satisfies \(a^N=1\), and \(a\chi(k)=a^{1+2k}\) is an exact translation. Supported even frequencies can still be recovered with the third-order rows of the cited result.

**Lower bound within this design.** If \(|S|=o(\log M)\), no uniform stability constant is possible. Choose an integer \(Q\to\infty\) with \(Q^{|S|}<M\). Pigeonhole the \(M\) vectors \((ms/M\bmod1)_{s\in S}\) into \(Q^{|S|}\) equal boxes. Their difference supplies a nonzero \(m\bmod M\) with \(\|ms/M\|_{\mathbf R/\mathbf Z}\le1/Q\) for all \(s\). Define
\[
 f(k)=\exp(i\sin(2\pi m(k+1/2)/M)).
\]
It satisfies reality, and both \(f(k+s)\overline{f(k)}\) and \(\lambda_s\) are \(1+O(1/Q)\) uniformly, so all selected tests have \(o(1)\) error.

Yet \(f\) stays a fixed RMS distance from any phase character, even allowing arbitrary scalar phase. Its constant Fourier coefficient is real by symmetry and lies between \(\cos1\) and \(1-c_0\), with absolute \(c_0>0\): the sine has mean square \(1/2\), except for the order-two character when it has mean square 1, and \(1-\cos u\gg u^2\) for \(|u|\le1\). Each nonconstant Fourier coefficient has modulus at most \(\sqrt{1-\cos^21}<1\) by Parseval. This proves the discrepancy claim. Such ratios are realized by two real signals supported on the odd rail, by taking the first Fourier coefficients equal to one there and the second equal to the displayed \(f\).

Thus \(O(N)\) exact adjacent queries and dimension-free approximate recovery are genuinely different goals. \(O(N\log N)\) repeated-shift queries suffice for stability, while every repeated-shift family with \(o(N\log N)\) queries admits arbitrarily slow undetected phase drift. This lower bound does not cover arbitrary non-shift-invariant or adaptive sampling designs.
