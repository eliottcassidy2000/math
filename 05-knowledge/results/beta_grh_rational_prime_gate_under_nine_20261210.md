# A positive rational beta-GRH sign gate on \(X<p<9X\)

December 10, 2026. Improves the [positive compact beta gate](beta_grh_compact_positive_prime_band_sign_20261210.md) by using two windows with linked frequencies instead of three independent triangle bounds. No zero ordinates are used. The resulting criterion is an equivalence, not a proof of its eventual sign.

Set \(C=33/16\), \(A=C^3<9\), and define
\[
w(t)=(\min(1,C^2t)-\max(C^{-1},t))_+ .
\]
GRH for Dirichlet beta is equivalent to the following exact sign at all sufficiently large integer \(X\):
\[
\boxed{\sum_{X<p<C^3 X}\chi_4(p)\,w(X/p)\le0 .}
\]
The weights are nonnegative trapezoid weights in \(X/p\); every comparison is rational. Under beta GRH the left side is at most \(-c/(\sqrt X\log X)\) eventually for a fixed \(c>0\).

## Two shifted Mellin factors and their joint distortion

Put \(K(t)=t^{-2}w(t)\). This is the multiplicative convolution (measure \(du/u\)) of \(u^{-1}1_{[1/C,1]}(u)\) and \(u^{-2}1_{[1/C^2,1]}(u)\): multiplying the two powers leaves \(t^{-2}\int du\) over the displayed intersection. Hence
\[
M(s)=\int_0^\infty K(t)t^{s-1}dt
=\frac{1-C^{-(s-1)}}{s-1}\,\frac{1-C^{-2(s-2)}}{s-2}.
\]
Its zeros lie on the two vertical lines \(\Re s=1,2\), with the real central points on those lines removable and nonzero. It is zero-free throughout \(1<\Re s\le3/2\), positive at \(3/2\), and \(O((1+|\Im s|)^{-2})\) on each bounded vertical strip.

On \(s=3/2+i\gamma\), set \(x=\cos(\gamma\log C)\). The ratio to \(M(3/2)\) is bounded by
\[
\frac{|M(3/2+i\gamma)|}{M(3/2)}
=\frac{1/4}{1/4+\gamma^2}
 \sqrt{(1+a(1-x))(1+2b(1-x^2))},
\quad a=\frac{2\sqrt C}{(\sqrt C-1)^2},\quad b=\frac{2C}{(C-1)^2}.
\]
The \(x^2\) term uses the exact frequency doubling; taking the two worst phases independently loses the improvement. Here \(a<15.1\) (check by squaring the equivalent positive inequality), \(b<3.66\). Thus the expression inside the square root is bounded by \((16.1-15.1x)(8.32-7.32x^2)<159\) throughout \([-1,1]\). For an entirely rational bound, shift \(u=x+1/3\); the resulting polynomial is \(158.640888\ldots-10.22u-228.384u^2+110.532u^3\). As \(u\le4/3\), this is bounded by \(158.641-10.22u-81.008u^2<159\).

Under GRH use the centered product of the completed beta function \(\Lambda(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2)\beta(s)\), as in the [squared-tail zero budget](beta_grh_squared_prime_tail_eventual_sign_20261210.md), but evaluate at **1**, not 2:
\[
\sum_\rho (1/4+\gamma_\rho^2)^{-1}
=2\frac{\Lambda'}{\Lambda}(1)
=2\left[\tfrac12\log(4/\pi)-\tfrac12\gamma_{\rm E}
          +\beta'(1)/(\pi/4)\right]<0.158.
\]
One elementary certificate for the last inequality is \(\beta'(1)<0.1931,\ \pi/4>0.7853,\ \tfrac12\log(4/\pi)-\gamma_{\rm E}/2<-0.1678\). For the first, put \(f(m)=\log m/m\), \(d_j=f(2j+3)\). The first 16 terms of the Euler transform \(\sum_{k=0}^{15}2^{-k-1}\sum_{j=0}^k(-1)^j\binom kj d_j\) lie in \((0.19289,0.19292)\). They can be bounded rationally with \(\log m=2\sum_{h\ge0}((m-1)/(m+1))^{2h+1}/(2h+1)\) and a geometric tail (512 terms suffice for these \(m\)). The Euler tail is less than \(2^{1-16}\): use \(f(m)=\int_0^\infty e^{-mt}(-\gamma_{\rm E}-\log t)dt\), expand \(1/(1+e^{-2t})\) about \(e^{-2t}=1\), and bound \(\int_0^\infty e^{-3t}|\gamma_{\rm E}+\log t|dt<2\). This gives the strict certificate without sampling any zeros.

Consequently the normalized sum of the absolute zero coefficients is at most \(0.158\sqrt{159}/4<1/2\). The prime-square term supplies exactly \(1/2\) in the same units. This is a strict margin.

## Sign and converse

First insert \(\log p\) and replace the exponent 2 of \(p\) by \(2+v\), \(0\le v\le1\). Mellin inversion for the full Mangoldt sum shifts to \(\Re s=7/4+v\) under GRH, giving
\[
-X^{-3/2-v}\sum_\rho M(2+v-\rho)X^{i\gamma_\rho}+O(X^{-7/4-v}).
\]
The standard logarithmic derivative bounds off the zero line justify this shift; the two Mellin factors give summable \((1+|\gamma|)^{-2}\) decay, uniformly in \(v\). Removing prime squares subtracts \(X^{-3/2-v}(M(3/2+v)/2+o(1))\), by the prime number theorem and the change of variable \(t=X/p^2\); the error is uniform on \(v\in[0,1]\) since the support is fixed after scaling. Higher prime powers cost \(O(X^{-5/3-v}\log^2 X)\). Integrate in \(v\) to remove the logarithm, using \(\int_0^\infty p^{-v}dv=1/\log p\); the tail \(v>1\) costs \(O(X^{-2})\). The exponential factor \(X^{-v}\) concentrates at \(v=0\), so continuity and uniform summability of the zero multipliers give
\[
\sum_p \frac{\chi_4(p)}{p^2}K(X/p)
= -\frac{X^{-3/2}}{\log X}\left[
 \tfrac12 M(3/2)+\sum_\rho M(2-\rho)X^{i\gamma_\rho}+o(1)\right].
\]
By the strict absolute budget the bracket stays positive eventually. Multiplying by \(X^2\) gives the displayed rational sign test.

For the converse, the Mellin integral of the normalized sum on \(X\ge1\) is \(M(s)\sum_p\chi_4(p)p^{s-2}\) plus a term holomorphic in \(\Re s>0\). Euler prime powers are holomorphic for \(\Re s<3/2\); hence the log of beta yields a nonreal logarithmic singularity at \(2-\rho\) for an off-line zero with \(\Re\rho>1/2\), and none on the real detection interval. The multiplier cannot erase it. The gate \(K\) is globally Lipschitz with compact support, so the normalized statistic varies by \(O(X^{-2})\) between successive integers, using \(\sum_{p>X} p^{-3}=O(X^{-2})\). An eventual integer sign would make the negative normalized statistic plus a constant times \(X^{-2}\) eventually nonnegative on the reals. The one-sided Mellin argument of [the primorial criterion](square_divisor_primorial_one_sided_beta_grh_20261210.md) would then forbid such a singularity. The functional equation completes the equivalence.
