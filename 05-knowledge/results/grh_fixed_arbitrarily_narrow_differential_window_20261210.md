# A single arbitrarily narrow algebraic sign test for simultaneous GRH

**Exact equivalence.** Let a finite family consist of primitive nonprincipal Dirichlet \(L\)-functions, with rational weights \(a_\chi>0\), and optionally \(\zeta\) with rational weight \(a_0>0\) (put \(a_0=0\) if omitted). Given any rational \(A>1\) with \(A^4<2\), construct the fixed test below with prime-power window \([N,A^4 N]\). Then:
* On GRH for the family (including RH for \(\zeta\) if chosen), the test is strictly negative at **every** integer \(N\ge2\).
* If any of the chosen hypotheses fails, the test is positive at infinitely many integers.

The width \(A^4\) can be arbitrarily close to \(1\). The tradeoff is a large deterministic bias; the narrower-kernel obstructions for tests having only their natural prime-square bias do not apply. This is not a finite verification of GRH.

## 1. Fixed signed differential window

Put \(\sigma=3/2,\ w=\log A,\ \nu_j=\sigma+j\) for \(j=1,2,3,4\). Convolve \(e^{\nu_jt}\mathbf 1_{[0,w]}(t)\) over these four indices to obtain \(h(t)\), and set
\[
 B(s)=\int h(t)e^{-st}\,dt,\quad B_0=B(\sigma),\quad
 K(e^{-t})=h'(t)-\sigma h(t).
\]
Its Mellin transform is \(M(s)=(s-\sigma)B(s)\), by integration by parts. Since the four \(\nu_j\) are distinct rational numbers, the convolution is a sum of truncated, translated exponential terms by partial fractions. Thus \(K\) is \(C^1\) and is algebraic at rational arguments; \(B_0=\prod_{j=1}^4 (A^j-1)/j\) is rational. Convolution support gives \(K(y)=0\) outside \([A^{-4},1]\).

The zeros of the box factors lie on \(\Re s=\nu_j\). Therefore \(M\) has no zeros for \(\Re s<\sigma\), and \(M(s)<0\) for every real \(s<\sigma\). This is the difference from the [displaced two-tap test](grh_simultaneous_dirichlet_zeta_algebraic_window_20261210.md): no zero can sit on a strip of lost width to the left of \(\sigma\). The exact differential factor also removes the \(u=0\) contribution of a central zero. The deterministic bias below makes \(M(\sigma)=0\) harmless.

Set \(a=(A-1)/A\), \(W=a_0+\sum_\chi a_\chi\), and let \(q_\chi\) be the conductor of \(\chi\). Use the rational constants
\[
 \begin{aligned}
 C&=2500(2a_0+\sum_\chi(q_\chi+1)a_\chi),\\
 G&=24/a^2,\qquad G_1=36/a^2+96/a^3,\\
 S&=C(2+1296/a^4),\qquad \lambda=S+W(12G+G_1)+1 .
 \end{aligned}
\]
Use the positive rational \(D_m\) approximating \(\log m\) from [the simultaneous sign test](grh_simultaneous_dirichlet_zeta_algebraic_window_20261210.md#1-the-arithmetic-measurements): with \(k=\lfloor\log_2 m\rfloor,\ z=(m-2^k)/(m+2^k)\), it is the truncated sum \(2\sum_{j=0}^k(k3^{-2j-1}+z^{2j+1})/(2j+1)\). Define
\[
 \begin{split}
 T(N)={}&\sum_{p,j\ge1}
  \frac{a_0+\sum_\chi a_\chi\Re(\chi(p)^j)}{j\,p^{2j}}K(N/p^j)
       -a_0\sum_{m\ge2}\frac{K(N/m)}{m^2D_m}
       -\frac{\lambda B_0}{N^\sigma D_N}.
 \end{split}
\]
Only integers in the indicated short window appear in either sum. All evaluations and comparisons are algebraic.

## 2. An unconditional spectral budget

Write \(N_\mathcal F(t)\) for the weighted count of ordinates \(|\gamma|\le t\) of the nontrivial zeros (for a complex character, average it and its conjugate). Then \(N_\mathcal F(t)\le Ct^2\) for \(t\ge1\). For \(t\ge5\), the stronger individual bound \(100(q+1)t^2\) follows immediately from [Bennett–Martin–O'Bryant–Rechnitzer, Corollary 1.2](https://arxiv.org/abs/2005.02989), or for \(q=1\) from [Hasanalizade–Shen–Wong, Corollary 1.2](https://arxiv.org/abs/2107.06506) counting both signs. For \(1\le t\le5\), use the bound at \(5\).

For \(0\le u\le1\), each normalized box factor \(B_j(\sigma+u-i\gamma)/B_j(\sigma)\) has modulus \(\le1\). Its exact exponential quotient also bounds the modulus by \(3/(w|\gamma|)\) when \(\gamma\ne0\), because \(A^4<2\). Thus
\[
 \frac{|M(\sigma+u-i\gamma)|}{B_0}
   \le \begin{cases}2 &|\gamma|\le1,\\
       162/(a^4|\gamma|^3)&|\gamma|>1 .
       \end{cases}
\]
Here \(w>a\) and \(|u-i\gamma|\le1+|\gamma|\). The dyadic tail of \(\sum_{|\gamma|>1}|\gamma|^{-3}\) is at most \(8C\), using both signs with their weights. Hence the full normalized budget is at most \(S\), uniformly in \(u\). It requires no table, central multiplicity, or minimum zero ordinate.

For the error estimates, write \(g(t)=e^{-\sigma t}h(t)/B_0\) as a convolution of four probability densities. Each has sup norm \(\le2/w\) and first distributional derivative of total variation \(\le4/w\), including endpoints. Taking first and second derivatives on distinct factors gives \(\|g'\|_\infty\le8/w^2\), \(\|g''\|_\infty\le32/w^3\). Since \(K(e^{-t})=B_0 e^{\sigma t}g'(t)\) and \(e^{\sigma t}<3\) on the support, \(\|K\|_\infty\le B_0G,\ \|yK'(y)\|_\infty\le B_0G_1\).

## 3. Strict forward sign for every integer

As in the [simultaneous test](grh_simultaneous_dirichlet_zeta_algebraic_window_20261210.md#2-forward-implication), insert \(\log(p^j)p^{-ju}\) and integrate \(u\ge0\). In the zeta case first replace its discrete center by \(\int_2^\infty K(X/t)/(t^2\log t)\,dt\); its weighted version cancels the pole exactly for \(X\ge2\). On GRH the [compact explicit formula](https://www.cs.uleth.ca/~kadiri/articles/explicit_zerofree_regions_for_dirichlet_l_functions.pdf) and the shifted budget on \(0\le u\le1\) give an absolute nontrivial-zero bound \(SB_0X^{-\sigma}/\log X\). The trivial-zero terms on this interval cost at most \(2WGB_0 X^{-2}/\log X\): their real integer locations are \(\le0\), and bound their geometric sum by \(\sum_{k\ge0}X^{-k}\le2\). The integrated \(u\ge1\) terms cost at most \(4WGB_0X^{-2}\). Indeed, the prime-power part is bounded by \(WGB_0\sum_{X\le p^j\le A^4X}(p^j)^{-3}\le3WGB_0X^{-2}\); a prime power has a unique base and exponent. The remaining continuum part costs at most \(a_0GB_0 X^{-2}\) by integration from \(X\) to infinity with \(\log t\ge\log2>1/2\).

For the center discretization, the rational log approximation gives \(0\le\log m-D_m\le1/(3m^2)\), since the geometric tail is at most \((k+1)/(12\cdot9^k)\le1/(12\cdot4^k)<1/(3m^2)\). Also \(D_m\ge2/3\). Thus replacing \(D_m\) by \(\log m\) in the center costs at most \(2GB_0X^{-2}\) before multiplying by \(a_0\); use \(|1/D_m-1/\log m|\le3/(4m^2)\) and at most \(3X\) terms. For the sum versus integral, the integrated absolute derivative of \(K(X/t)/(t^2\log t)\) costs at most \(B_0(G_1+4G)X^{-2}\), using \(\log t>1/2\) and integrating \((2G_1+8G)B_0t^{-3}\). The kernel vanishes at the endpoints so this is also a bound for the full discrete error. In the bias term \(D_N\le\log N\) only makes the subtraction stronger.

Collecting, at integers \(X=N\ge2\),
\[
 \frac{X^\sigma\log X}{B_0}T(X)
 \le S-\lambda+W\left[2G X^{-1/2}+(10G+G_1)X^{-1/2}\log X\right]<0 .
\]
The last inequality uses \(X^{-1/2}<1\) and \(X^{-1/2}\log X\le2/e<1\). No asymptotic cutoff is hidden in this bound.

## 4. Converse for this same fixed window

Replace the discrete center by its continuum version and \(D_N\) in the bias by \(\log X\) for real \(X\ge2\). This changes the integer values by \(O(X^{-2})\); the real function has derivative \(O(X^{-2})\) by the kernel bounds. Eventual nonpositivity on the integers therefore implies eventual nonpositivity on the real line after a further \(O(X^{-2})\) subtraction.

The Mellin transform is as in [the simultaneous converse](grh_simultaneous_dirichlet_zeta_algebraic_window_20261210.md#3-converse-and-the-real-axis-pole-cancellation). The optional \(\zeta\) pole is canceled by the continuum center. Away from zeros it is the weighted Euler logarithm sum times \(M(s)\), plus terms locally analytic in \(1<\Re s<\sigma\). If there is an off-line zero with \(\Re\rho>1/2\), its logarithmic singularity at \(2-\rho\) cannot be killed by this \(M\); positive weights prevent cancellation among logarithms. If none of the chosen functions has a real zero in \((1/2,1)\), Landau's theorem for the one-signed tail contradicts the nonreal singularity and the intervening real regularity. If there is a real zero, take the largest \(\beta\); at \(2-\beta\) the log sum tends to \(-\infty\) from the left, but \(M(2-\beta)<0\). The transform would then tend to \(+\infty\) while it is still the integral of an eventually nonpositive tail, again by Landau's theorem with the tail starting after the sign cutoff. This contradiction proves infinitely many positive integer tests whenever the family fails GRH.

The point is to keep the two decisions separate: a differential multiplier determines what singularities survive and their signs, while the deterministic bias dominates the known spectral norm. This changes neither the zero location nor the hypothesis tested.
