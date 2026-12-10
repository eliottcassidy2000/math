# One rational residue-variance comparison tests an entire Dirichlet modulus

The seminar's [single-character quadratic sign](https://app.slack.com/archives/C0CR5PHT4LR/p1796870962294849) can be turned into **one rational comparison for all characters of a modulus at once**, including complex characters. No character phases need be evaluated. A second benefit is that the calibration can itself be an exact sum on prime squares, so no fractional prime weights are required. With an optional rational quadrature for the scalar principal main term, the same comparison also detects ordinary RH.

Fix \(q\ge2\), \(d=\phi(q)\), and use the positive [squared-gate stencil](beta_grh_compact_positive_prime_band_sign_20261210.md) with dilation 2, written in the \(X/p\) coordinate as
\[
 k(t)=\Big[\prod_{j=0}^2 (1-2^{-j}D_2)\Big](1-t)_+^2,
 \qquad D_2f(t)=f(2t).
\]
It is nonnegative and supported on \(1/8\le t\le1\) by the divided-difference argument. For integer \(X\) form the exactly rational data
\[
 W_a=\sum_{\substack{X<p<8X\\p\equiv a\ (q)}}
           p^{-2}k(X/p),\qquad
 B=\sum_{\substack{X<p^2<8X\\p\nmid q}}
           p^{-4}k(X/p^2),\qquad
 C_q=40+5\lceil\log_2(q+1)\rceil .
\]
Let \(a\) range over the reduced residues and \(\overline W=d^{-1}\sum_a W_a\). Then
\[
 \boxed{\ \sum_a(W_a-\overline W)^2\le C_q^2 B^2
       \quad\text{at all sufficiently large integer }X\ }
\]
is equivalent to GRH for **all nonprincipal characters modulo \(q\)**. One can include ordinary RH by replacing \(\overline W\) with \(I_X/d\), where \(I_X\) is a rational approximation within \(O(X^{-2})\) to
\[
 I(X)=\int_X^{8X}t^{-2}k(X/t)\frac{dt}{\log t}.
\]
This modified comparison is equivalent to GRH for all characters modulo \(q\), principal included. These are only criteria; the comparison is not proved independently of GRH.

## Why the same explicit budget covers the entire character group

Let \(M(s)=B(s,3)\prod_{j=0}^2(1-2^{-s-j})\), where here \(B(s,3)=2/[s(s+1)(s+2)]\) is the beta integral, distinct from the prime-square sum. Put \(s_*=3/2\). The ordinary prime number theorem gives the exact calibration \(B\sim M(s_*)X^{-3/2}/\log X\). The absence of \(1/2\) in this formula is because the measure is log-free: setting \(u=p^2\) in \(dp/\log p\) gives \(du/(\sqrt u\log u)\).

For any nonprincipal \(\chi\bmod q\), apply the compact Mellin contour first with \(\log p\) and extra exponent \(p^{-u}\), then integrate in \(u\) to remove the logarithm. This is the same absolutely summable squared-gate calculation as in the [compact sign criterion](beta_grh_compact_positive_prime_band_sign_20261210.md). Under GRH it bounds the absolute Fourier coefficient
\[
 \left|\sum_a\chi(a)W_a\right|
 \le B\left(1+\sum_{\rho_\chi}
                \frac{|M(2-\rho_\chi)|}{M(3/2)}+o(1)\right).
\]
The \(1\) is a bound on the prime-square contribution by its positive weight; no assumption about whether \(\chi^2\) is principal is needed. The finitely many Euler factors at \(p\mid q\) disappear as \(X\) grows; one may therefore use the primitive character of conductor \(f\mid q\). For a complex character the same contour works, without pairing its own ordinates. To bound its reciprocal-square zero sum, pair **the two completed functions for \(\chi\) and \(\overline\chi\)**, whose product is self-dual about \(1/2\). Conjugation gives equal reciprocal-square sums, so
\[
 \sum_{\rho_\chi}\frac1{9/4+\gamma^2}
 =\frac23\Re\,\frac{\Lambda'}{\Lambda}(2,\chi)
 \le \frac{\log q}{3}+2.
\]
The upper bound follows from the conductor, the two bounded digamma possibilities, and \(|L'/L(2,\chi)|\le\sum_{n\ge2}\log n/n^2<2\). Likewise for the principal character use completed \(\xi\) and subtract the simple pole contribution at 1; the reciprocal-square bound is smaller than the same display. The remaining principal Fourier coefficient after subtraction of \(I(X)\) has the same bound above. For the log-removal integration its pole term is exactly \(I(X)\), not merely the first term of its asymptotic expansion.

On the line, the dilation polynomial's normalized distortion is
\(\prod_{j=0}^2(1+2^{-3/2-j})/(1-2^{-3/2-j})<4\). The beta factor's absolute ratio to its value at \(3/2\) is at most \((15/4)/(9/4+\gamma^2)\). The complete zero budget is consequently at most \(5\log q+30\). The integer \(C_q\) leaves strict slack, uniformly across the finite group. Parseval now proves the original inequality with no character values in its statement:
\[
 d\sum_a (W_a-\overline W)^2
 =\sum_{\chi\ne1}\left|\sum_a\chi(a)W_a\right|^2.
\]
Replacing \(\overline W\) by \(I_X/d\) adds exactly the squared principal error to the right side. The scalar quadrature can use a rational mesh of length \(1/X\) on \(1\le z=t/X\le8\); the fixed Lipschitz kernel and approximation of \(\log(Xz)\) by its elementary convergent series give an \(O(X^{-2})\) error after the outside factor \(X^{-1}\).

## Why a single comparison detects every bad zero

By Parseval the inequality bounds each Fourier coefficient by \(\sqrt d C_q B\). Passing from integer to real cutoffs costs \(O_q(X^{-2})\), since the compact rational kernel is Lipschitz and the prime weights sum to \(O(X^{-1})\). Hence its Mellin transform on \(X\ge1\) is holomorphic in \(1<\Re s<3/2\). In that strip the only possible off-line zero singularities come from \(M(s)\log L(2-s,\chi)\); the prime powers give a holomorphic remainder. A nonreal or real zero with \(\Re\rho>1/2\) produces a nonremovable logarithmic singularity at \(2-\rho\), because \(M(s)\) has no zeros for \(\Re s>0\). The positive variance comparison precludes both signs of a deviation and therefore does not need a Landau sign argument or a moving exceptional-zero root.

For the optional principal term, the Mellin transform of \(I(X)\) gives the same \(M(s)\) times the continuous prime model \(\int_2^\infty t^{s-2}dt/\log t\), up to finite-interval holomorphic terms. Its only logarithmic singularity is at \(s=1\), as follows by differentiating the continuous model in \(s\); no off-line zeta zero can be canceled by it. All missing halves follow by the Dirichlet functional equations. Thus the spatial variance over residue classes and the spectral sum over characters have exactly the same detection power, with a single real rational comparison on each cutoff.


## Any fixed rational bandwidth, still with the exact square calibration

The [short-band observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796870970982049) also works with this **prime-square** denominator. For any \(A>1\), choose a rational \(R>1\) with \(R^2<A\), and use
\[
 k_R(t)=t^{-2}\big(\min(1,Rt)-\max(1/R,t)\big)_+
\]
in the prime weights, square weights, and (if retained) principal integral, on the same band \(X<p<R^2 X\) or \(X<p^2<R^2X\) as appropriate. This is exact rational arithmetic on the two prime ranges. Take the explicit rational threshold
\[
 C_{q,R}=10+9\left(\frac{R+1}{R-1}\right)^2
                       \bigl(\lceil\log_2(q+1)\rceil+2\bigr)
\]
in place of \(C_q\). The Mellin factors are \((1-R^{-(s-j)})/(s-j)\) for \(j=1,2\), with removable values at their real centers. They have no zeros in the **open** detection strip \(1<\Re s<3/2\), and quadratic vertical decay is sufficient for the same explicit formula. On the line \(3/2\) their normalized absolute multiplier is at most
\[
 \frac{\coth^2(\log R/4)}{4(1/4+\gamma^2)}
 \ \le\
 \frac{9\,((R+1)/(R-1))^2}{9/4+\gamma^2}.
\]
Indeed use \(\coth(\log R/4)=(\sqrt R+1)/(\sqrt R-1)\le2(R+1)/(R-1)\) and \((9/4+\gamma^2)/(1/4+\gamma^2)\le9\). The previous conductor bound proves the stated threshold with slack. All the Fourier and principal-term arguments are unchanged. This gives an explicit bandwidth-dependent constant without computing any zero, and avoids rounding a fractional power in the reference budget or a square root of the cutoff in the inequality.
