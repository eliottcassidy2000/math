# A 3.09× algebraic prime window for the conductor-three GRH sign

**Proved equivalence; effective sign conditional on Dirichlet GRH for \(\chi_{-3}\) only.** Three unequal compact log boxes, tilted by different rational exponents just above \(3/2\), give a nonnegative algebraic kernel on a single window of ratio \(R<3.09\). Its prime sum is strictly negative for every real \(X\ge e^{3000}\) under that GRH; eventual nonpositivity on the integers implies the same GRH. This narrows the previous [3.34× gate](grh_chi3_single_window_below_3p34_20261210.md), at the cost of a larger sufficient cutoff here. The [1.805× obstruction](grh_chi3_window_psd_barrier_20261210.md) remains far below this construction; no optimality is claimed.

## The fixed kernel and its algebraic arithmetic

Let \(\sigma=3/2\), \(a=(1000001/1000000)^{2000}\), and use
\[
 \begin{split}
 (A_0,A_1,A_2)&=(a^{112},a^{42},a^{200}),&B&=a^{105},&u_0&=19/50,\\
 \nu_j&=\sigma+j/1000,&
 M(s)&=\prod_{j=0}^2\frac{1-A_j^{\nu_j-s}}{s-\nu_j}
       \cdot\frac{1+2u_0B^{\sigma-s}+B^{2(\sigma-s)}}{2(1+u_0)}.
 \end{split}
\]
Each first factor is the Mellin transform of \(v^{-\nu_j}\mathbf1_{[1/A_j,1]}(v)\). The product convolves them multiplicatively, and the last factor takes a positive combination of three log translations. Thus \(M\) is the Mellin transform of a nonnegative \(C^1\) piecewise smooth \(K\) supported in \([1/R,1]\), where
\[
                          R=A_0A_1A_2 B^2=a^{564}<3.09.
\]
Define \(H(X)=\sum_p\chi_{-3}(p)p^{-2}K(X/p)\), \(M_0=M(\sigma)>0\). For rational \(X>0\), every term in this finite sum is a real algebraic number. To see this, the inverse Mellin transform of \(\prod_j(s-\nu_j)^{-1}\) is \(\mathbf1_{0<v\le1}\sum_j c_jv^{-\nu_j}\) for rational \(c_j\), by partial fractions with distinct exponents. All dilation knots and all coefficients of the remaining finite dilation operator are rational: \(A_j^{\nu_j}\) is rational since \(2000\nu_j\) is integral, and so is \(B^\sigma\). Thus there are no logarithmic evaluations in the arithmetic gate itself. Analytically the zero lines of the first three factors are \(\Re s=\nu_j\), with the real removable points excluded. The last factor has its polynomial roots on the unit circle and hence its zeros on \(\Re s=\sigma\). Consequently \(M\) never vanishes on \(1<\Re s<\sigma\).

## Exact critical-line budget

Set \(w_j=\log A_j\), \(\eta_j=\nu_j-\sigma\) and \(v_0=\log B\). At \(\sigma-i\gamma\), the normalized \(j\)-th box factor is the Fourier transform of the probability density proportional to \(e^{\eta_j t}\) on \([0,w_j]\). Its modulus is bounded by
\[
 \frac{2}{|\gamma|w_j}
 \sqrt{\sin^2(\gamma w_j/2)+\sinh^2(\eta_j w_j/2)} .
\]
This follows by factoring \(e^{(\eta_j+i\gamma)w_j/2}\) from the numerator and using \(\sinh x\ge x\). For \(\eta_j=0\) it is the sinc identity. The last factor has normalized modulus \(|\cos(\gamma v_0)+u_0|/(1+u_0)\). For the finite head use \(\sinh(\eta_jw_j/2)<1/2000\) when \(j>0\), and zero when \(j=0\). In the tail the square root is at most \(\cosh(\eta_jw_j/2)<1+10^{-6}\). Both elementary bounds follow by geometric domination of the Taylor tails at \(\eta_jw_j/2<1/2500\).

The [BigInt interval replay](../../04-computation/experiments/grh_chi3_narrow_algebraic_window_20261210.js) uses the same complete 110 positive [Platt–LMFDB intervals](https://www.lmfdb.org/L/1/3/3.2/r1/0/0/Reliability) below 195, both signs, and the same [Bennett–Martin–O'Bryant–Rechnitzer](https://arxiv.org/abs/2005.02989) count used in the earlier gate, subtracting the verified count 220 in the partial sum formula for the tail. Outward bounds on head and tail are \(0.469643\) and \(0.024826\), respectively. In particular
\[
                         \sum_\rho |M(\sigma-i\gamma)|<0.4945 M_0
\]
on GRH. There is no central zero. The replay also bounds \(R<e^{1.128}<3.09\), and no numerical phase search is needed to use the fixed parameters.

## Effective comparison of zero and square terms

For \(u\ge0\), a normalized box on the shifted line is
\[
 F_j(u-i\gamma)=
  \frac{\int_0^{w_j} e^{(\eta_j-u+i\gamma)t}\,dt}
       {\int_0^{w_j}e^{\eta_j t}\,dt}.
\]
The exact exponential fraction gives \(|F_j|\le 2.002/(w_j|\gamma|)\) and \(|F'_j|\le (2.002/(w_j|\gamma|))(w_j+1/8)\), since \(|\gamma|>8\) and \(e^{\eta_jw_j}<1.001\). The last factor has normalized modulus at most 1 on these lines and derivative bounded by \(2\log B\) by positivity of its three taps. Thus \(|M'|/M_0\le1760/|\gamma|^3\), using \(w_0>.22,\ w_1>.08,\ w_2>.39\) and \(\log R<1.128\). The [verified inverse-cube ordinate sum](grh_chi3_effective_single_window_cutoff_20261210.md#uniform-control-of-the-zero-coefficient) is \(<0.0073\). On the real axis the normalized derivative is at most \(\log R\) by positivity and compact support. Consequently
\[
  \frac1{M_0}\left(\sum_\rho|M(\sigma+u-i\gamma)|-\tfrac12 M(\sigma+u)\right)
                 \le -0.0055+14u .
\]
The normalized log-coordinate kernel \(e^{-\sigma t}K(e^{-t})/M_0\) is a convolution of three probability box densities and a three-tap probability measure. Its supremum is \(<3\) by the widest box, and its derivative supremum \(<30\) by using the variation \(<6\) of that box and the supremum \(<5\) of the middle-width box. Since \(e^{\sigma\log R}<6\), this gives \(\|K\|_\infty/M_0<18,\ \|vK'(v)\|_\infty/M_0<207\).

Now integrate the compact log-weighted explicit formula against \(X^{-u}du\) after taking the standard factor \(X^{-\sigma}\), just as in the [earlier effective cutoff](grh_chi3_effective_single_window_cutoff_20261210.md#weighted-prime-sum-squares-and-higher-powers). For \(0\le u\le1\), the prime-square main term is \(\tfrac12X^{-\sigma-u}M(\sigma+u)\). For its error, \(f(t)=t^{-4-2u}K(X/t^2)\) satisfies \(t|f'(t)|/M_0\le522t^{-4-2u}\). Applying [Axler's unconditional theta estimate](https://math.colgate.edu/~integers/s52/s52.pdf) on \(t\ge\sqrt X\), integration by parts costs at most \(M_0X^{-\sigma-u}210/(\log X)^3\). Higher prime powers cost at most \(60 M_0X^{-\sigma-u}(\log X+2)^2X^{-1/6}\) by counting all possible bases. Trivial zero terms are nonpositive. The integral over \(u\ge1\) costs at most \(72M_0X^{-2}\) by the trivial prime count and direct integration. Thus, with \(\ell=\log X\),
\[
 \frac{\ell X^\sigma H(X)}{M_0}\le
 -0.0055(1-X^{-1})+\frac{14}{\ell}
 +\frac{210}{\ell^3}+60(\ell+2)^2 e^{-\ell/6}+72\ell e^{-\ell/2}.
\]
All positive terms decrease from \(\ell=3000\) onward; substituting 3000 (the exponential terms are smaller than \(10^{-10}\), already using \(e>2\)) gives a value \(<-1/1500\). This proves the uniform negative sign without RH for zeta.

## Converse and three archive transfers

The Mellin transform of \(H\) is \(M(s)\sum_p\chi_{-3}(p)p^{s-2}\) in its initial strip. In \(1<\Re s<3/2\) the possible nonreal singularities of the prime series come from \(\log L(2-s,\chi_{-3})\); the higher prime powers are analytic there. There are no real zeros in question, since pairing the two nonzero residue classes in the real Dirichlet series gives \(L(t,\chi_{-3})>0\) for \(t>0\). Failure of GRH supplies a corresponding nonreal singularity and the new \(M\) cannot cancel it. The [Landau converse for eventual integer signs](grh_chi3_single_window_below_3p34_20261210.md#3-the-single-test-converse) applies: \(H'(X)=O(X^{-2})\) by the compact support and bounded derivative, so an \(O(X^{-2})\) majorant passes from integers to the real line without altering the detection strip. Thus nonpositivity for all integers \(X\ge e^{3000}\) is equivalent to the stated GRH.

[S225's rooted transfer](../../00-navigation/S225.md) prompted composing several positive factors without erasing the retained state; [S251's flank compiler](../../00-navigation/S251.md) prompted moving the two outer tilts independently while keeping all knots rational; [S270's exact queries](../../00-navigation/S270.md) prompted preserving algebraic evaluations despite choosing parameters from Fourier magnitudes. The open optimization is to reduce both the width and the elementary derivative cutoff without moving zeros into the detection strip.
