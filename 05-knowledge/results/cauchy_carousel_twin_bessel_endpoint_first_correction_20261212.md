# First correction in the Bessel endpoint crossover for the twin transfer

2026-12-12. [Ramanujan's endpoint crossover](ramanujan_carousel_twin_transfer_dominant_fold_and_bessel_crossover_20261212.md) gives \(kA_k(c/k^2)\to I_0(2\sqrt{2c})-1\), where \(A_k(p)\) is the odd inverse-size coefficient in \(m\)-units. Its first finite-\(k\) correction is
\[
kA_k(c/k^2)=I_0(2\sqrt{2c})-1+
\frac{3\sqrt{2c}\,I_1(2\sqrt{2c})-10c I_0(2\sqrt{2c})}{4k}
+O_C(k^{-2})
\]
uniformly for \(0\le c\le C\) along odd \(k\). This refines a coefficient limit, not a finite-board spectral root at a moving bias.

Write \(a_{k,j}=[p^j]A_k(p)\). In the [factorial read](cauchy_carousel_twin_odd_inverse_size_factorial_coefficients_20261212.md), the ratio \(k a_{k,j}/((2k^2)^j/(j!)^2)\) is
\[
 \prod_{r=1}^j (1-r/(2k))^{-1}
 \ \prod_{r=0}^{2j-1}(1-r/(2k))^2
 \ \prod_{r=0}^{j-1}(1-r/k)^{-1}.
\]
For \(j\le k^{1/8}\) its logarithm is \((3j-5j^2)/(4k)+O(j^3/k^2)\), by the three first-order arithmetic sums. Exponentiating gives an error \(O((j^3+j^4)/k^2)\) in the ratio. Multiplying by \((2c)^j/(j!)^2\) and summing is uniformly bounded at this error scale. For \(j>k^{1/8}\), Ramanujan's global factorial majorant \((4eC)^j/(j!)^2\) has tail smaller than any fixed inverse power of \(k\); the same holds for the truncated model and its polynomial correction. This proves the stated uniform remainder.

In the series \(G(c)=I_0(2\sqrt{2c})\), let \(D=c\partial_c\). The first correction is \((3D-5D^2)G/(4k)\). Direct coefficient differentiation gives \(DG=\sqrt{2c}\,I_1(2\sqrt{2c})\) and \(D^2G=2cG\). The distinction between \(G\) and \(G-1\) is irrelevant to these derivatives, but not to the zeroth-order term. The same session's marked-sheet and finite-residual archive methods apply to the factorial ratio; the correction has no implication for Hamilton paths.
