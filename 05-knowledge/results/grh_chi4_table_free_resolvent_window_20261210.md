# A table-free finite prime-window criterion for Dirichlet beta GRH

**Proved equivalence, with an explicit conditional cutoff.** For \(\chi_{-4}\), a single nonnegative algebraic kernel supported on a multiplicative window of ratio less than **7.16** gives
\[
 \mathrm{GRH}\bigl(L(s,\chi_{-4})\bigr)
 \quad\Longleftrightarrow\quad
 H(X)\le 0\quad\text{for every integer }X\ge e^{230}.
\]
Under that GRH the sign is strict on the full real range, with \(H(X)<-M(3/2)X^{-3/2}/(1000\log X)\). This is the conductor-four character only; no RH assumption for \(\zeta\) is used. No zero table, certified ordinates, or numerical search for low zeros enters the proof. The main replacement for the [conductor-three ordinate budget](grh_chi3_narrow_algebraic_window_20261210.md) is a divided difference of two real-axis logarithmic derivatives of the completed \(L\)-function.

## 1. Real-axis readings bound the entire zero contribution

Write \(\beta(s)=L(s,\chi_{-4})\) and
\[
 \Lambda(s)= (4/\pi)^{(s+1)/2}\Gamma((s+1)/2)\beta(s).
\]
It is entire of order one; its functional equation is \(\Lambda(s)=\Lambda(1-s)\) (root number \(+1\)). The alternating real series is positive for \(s>0\); in particular the center is nonzero. Under GRH, writing \(\rho=1/2+i\gamma\) and counting multiplicities, paired Hadamard factors then give
\[
 E(a):=\frac{\Lambda'(1/2+a)}{a\Lambda(1/2+a)}
                      =\sum_\gamma\frac1{\gamma^2+a^2}.
\]
Pair the ordinates \(\gamma,-\gamma\); the two genus-one corrections cancel, and evenness cancels the remaining exponential linear factor. Both signs of \(\gamma\) are included on the right. By [Bennett–Martin–O'Bryant–Rechnitzer, Theorem 1.1](https://arxiv.org/abs/2005.02989), there are no such zeros at height at most \(T=11/2\), since \(\log(15/\pi)<1.567\).

Use \(a=1/2,\ b=3/2\). Put \(S_j=\sum_\gamma|\gamma|^{-j}\). The pointwise inequalities above height \(T\), and Cauchy–Schwarz for the odd moment, give
\[
 \begin{aligned}
 S_2&\le (1+a^2/T^2)E(a),\\
 S_4&\le (1+a^2/T^2)(1+b^2/T^2)\,
                         \frac{E(a)-E(b)}{b^2-a^2},\\
 S_3&\le \sqrt{S_2S_4}.
 \end{aligned}
\]
The difference in the second line is exact before the two height correction factors: it represents the sum of reciprocal products \((\gamma^2+a^2)^{-1}(\gamma^2+b^2)^{-1}\). This is what allows a much stronger bound on the high moment than substituting the height floor into \(S_2\) alone.

The [outward interval replay](../../04-computation/experiments/grh_chi4_resolvent_window_20261210.js) encloses \(E(a)\) near \(0.155567980\), \(E(b)\) near \(0.152061673\), and certifies \(S_3<0.0173\), retaining the full interval for tighter calculations. It uses
\[
 aE(a)=\tfrac12\log(4/\pi)+\tfrac12\psi((1/2+a+1)/2)
                          +\beta'(1/2+a)/\beta(1/2+a).
\]
The two digamma values are \(-\gamma_{\!E}\) and \(2-2\log2-\gamma_{\!E}\), with \(\gamma_{\!E}\) bracketed by the Euler–Maclaurin harmonic expansion at 128. For the beta data use 50 terms of the Euler transform of the alternating series. For \(b_n(s)=(2n+1)^{-s}\), set \(\Delta b_n=b_n-b_{n+1}\). Each \(\Delta^k b_0(s)\) is the expectation of \((1-e^{-2t})^k\) for gamma-distributed \(t\) with shape \(s\), rate one, and hence is between zero and one. Its derivative is the expectation of the same function times \(\log t-\psi(s)\), whose absolute expectation is at most \(\sqrt{\psi'(s)}<2\) at \(s=1,2\), using the trigamma series. Accordingly the Euler-transform tails for \(\beta,\beta'\) are bounded respectively by \(2^{-50},2^{1-50}\). The replay uses only integers, positive atanh series for logarithms, Machin's formula for \(\pi\), and outward division. There is no need to recover any individual ordinate.

## 2. The fixed algebraic gate

Put \(\sigma=3/2\), \(A=(1000001/1000000)^{656000}\), \(w=\log A\), and \(\nu_j=\sigma+j/1000\) for \(j=0,1,2\). Define
\[
 M(s)=\prod_{j=0}^2\frac{1-A^{\nu_j-s}}{s-\nu_j},
 \qquad H(X)=\sum_p\chi_{-4}(p)p^{-2}K(X/p),
 \qquad M_0=M(\sigma),
\]
where \(K\) is the multiplicative convolution of \(v^{-\nu_j}\mathbf1_{[1/A,1]}(v)\). It is nonnegative, \(C^1\) and piecewise smooth, and supported on \([1/R,1]\) with \(R=A^3=e^{3w}<7.16\). Each factor has zeros only on \(\Re s=\nu_j\) (the real point \(\nu_j\) is removable), so there are no cancellations in the detection strip \(1<\Re s<\sigma\). Distinct rational exponents make the arithmetic evaluations algebraic: partial fractions of the denominator give a rational linear combination of \(v^{-\nu_j}\mathbf1_{v\le1}\); each dilation \(A\) and each coefficient \(A^{\nu_j}\) is rational. Consequently only finitely many real algebraic operations and comparisons are needed at an integer \(X\).

At \(\sigma+u-i\gamma\), the normalized box factor is the ratio of \(\int_0^w e^{(\eta_j-u+i\gamma)t}\,dt\) to \(\int_0^w e^{\eta_jt}\,dt\), with \(\eta_j=\nu_j-\sigma\). At \(u=0\), refactoring the numerator gives
\[
 |F_j(0)|\le \frac{2\cosh(\eta_j w/2)}{w|\gamma|}
            <\frac{2.000002}{w|\gamma|}.
\]
For \(u\ge0\), the exact quotient and its derivative give
\[
 |F_j(u)|\le\frac{2.003}{w|\gamma|},\qquad
 |F'_j(u)|\le\frac{2.003}{w|\gamma|}(w+1/T).
\]
In these inequalities the normalization is at \(u=\gamma=0\), \(0.6559<w<0.656\), and \(e^{\eta_jw}<1.002\). Since \(w+1/T<0.84\), the zero budget at \(u=0\) is \(<0.4892 M_0\) and its possible increase up to \(u\) is bounded by \(3\cdot0.84(2.003/w)^3 S_3M_0u\). The square coefficient has derivative at most \(3w M_0/2\) in magnitude after multiplying by \(1/2\). The certified bounds give
\[
       \sum_\rho|M(\sigma+u-i\gamma)|-\tfrac12M(\sigma+u)
                            \le M_0(-0.0108+2.23u).
\]

## 3. From the spectral budget to a finite cutoff

Write \(\ell=\log X\) and \(P_u(X)=\sum_p\chi_{-4}(p)\log p\,p^{-2-u}K(X/p)\). Then \(H=\int_0^\infty P_u\,du\). For the von Mangoldt weighted sum the compact [Dirichlet explicit formula](https://www.cs.uleth.ca/~kadiri/articles/explicit_zerofree_regions_for_dirichlet_l_functions.pdf) gives the zero coefficients \(-X^{\rho-2-u}M(2+u-\rho)\). Drop the nonpositive trivial-zero terms, and subtract prime powers as in the [conductor-three effective proof](grh_chi3_effective_single_window_cutoff_20261210.md#weighted-prime-sum-squares-and-higher-powers). There is no pole term.

For precision, the normalized log-kernel \(e^{-\sigma t}K(e^{-t})/M_0\) is three convolved probability boxes. Each has supremum \(<1.53\) and variation \(<3.06\), including its endpoints. Thus the convolved density has supremum \(<1.53\), derivative supremum \(<4.69\); multiplying back by \(e^{\sigma t}<20\) gives \(\|K\|_\infty/M_0<31\), \(\|vK'(v)\|_\infty/M_0<140\). For \(0\le u\le1\) the square term, with the excluded prime 2 outside the window, is
\[
       \tfrac12 X^{-\sigma-u}M(\sigma+u)
                  + O_{\rm explicit}(200 M_0 X^{-\sigma-u}/\ell^3).
\]
Indeed for \(f(t)=t^{-4-2u}K(X/t^2)\) one has \(t|f'|/M_0<466 t^{-4-2u}\). Apply [Axler's unconditional Chebyshev bound](https://math.colgate.edu/~integers/s52/s52.pdf) on \(t\ge\sqrt X\ge e^{115}\) and integrate by parts; the constant is at most \(466(0.15)\cdot8/3<200\). Higher prime powers cost at most \(125 M_0X^{-\sigma-u}(\ell+2)^2X^{-1/6}\) by counting possible bases \(p\le(RX)^{1/3}\) for each exponent. The integrated \(u\ge1\) tail is at most \(250 M_0X^{-2}\), from \(RX<8X\) terms and \(\int_1^\infty \log p\,p^{-2-u}du=p^{-3}\). Thus
\[
 \frac{\ell X^\sigma H(X)}{M_0}\le
 -0.0108(1-X^{-1}) +\frac{2.23}{\ell}+\frac{200}{\ell^3}
          +125(\ell+2)^2e^{-\ell/6}+250\ell e^{-\ell/2}.
\]
For \(\ell\ge230\) all positive errors decrease. Substitution at 230, even with \(e>2\) in the exponential remainders, gives a strict value below \(-1/1000\). This proves the stated effective sign without using the Riemann hypothesis for \(\zeta\).

## 4. Converse and archive route

In the initial Mellin strip the transform is \(M(s)\sum_p\chi_{-4}(p)p^{s-2}\). In \(1<\Re s<3/2\) its possible nonreal singularities come from \(\log\beta(2-s)\); prime powers of order at least two are analytic there. There are no real zeros of \(\beta(t)\) for \(t>0\), by pairing the terms \((4k+1)^{-t}-(4k+3)^{-t}>0\). If GRH fails, the functional equation supplies a zero on the right of \(1/2\) in the critical strip, so the transform has a surviving nonreal logarithmic singularity in the detection region. To use integer signs, note \(H'=O(X^{-2})\) by bounded kernel derivative and its finite window. Subtract the corresponding \(O(X^{-2})\) upper majorant; the eventual real tail is nonpositive and the correction has no singularity in the detection strip. Landau's theorem for the one-signed tail now forces a real singularity at or before the surviving nonreal singularity, contradicting regularity along the intervening real axis. This is the [integer-sign converse](grh_chi3_single_window_below_3p34_20261210.md#3-the-single-test-converse) with positivity and the zero-free multiplier independently checked for beta.

[S203's staggered finite coverage](../../00-navigation/S203.md) suggested replacing a finite spectral census by one uniform witness. [S229's adjacent-defect calculus](../../00-navigation/S229.md) suggested subtracting the two resolvent readings before bounding their tails. [S270's exact query compiler](../../00-navigation/S270.md) suggested keeping the entire numerical certificate in portable interval arithmetic. These are methodological transfers only. This approach trades spectral width for independence from zero tables; using extra real-axis divided differences optimally is a separate problem.
