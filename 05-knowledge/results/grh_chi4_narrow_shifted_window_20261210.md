# A 4.34× prime-window criterion for Dirichlet beta GRH

**Proved equivalence, with an explicit conditional cutoff.** With the fixed nonnegative algebraic kernel below, \(\mathrm{GRH}(L(s,\chi_{-4}))\) is equivalent to \(H(X)\le0\) at every integer \(X\ge e^{105}\). The forward bound is strict for all real \(X\ge e^{105}\), with margin \(H(X)<-M(3/2)X^{-3/2}/(500\log X)\). The window ratio is \(R<4.34\), versus [7.16 in the table-free proof](grh_chi4_table_free_resolvent_window_20261210.md). Here just 24 positive zeros suffice. This does not assume RH for \(\zeta\), and the finite list is not used as a substitute for the forward GRH hypothesis.

## 1. The fixed filter

Put \(\sigma=3/2,\ a=(1000001/1000000)^{2000},\ (A_0,A_1,A_2)=(a^{138},a^{176},a^{87})\), \(B=a^{166}\), \(u_0=207/500\), and \(\nu_j=\sigma+j/1000\). Use
\[
 M(s)=\prod_{j=0}^2\frac{1-A_j^{\nu_j-s}}{s-\nu_j}\,
      \frac{1+2u_0B^{\sigma-s}+B^{2(\sigma-s)}}{2(1+u_0)},
 \qquad H(X)=\sum_p\chi_{-4}(p)p^{-2}K(X/p).
\]
Here \(K\) is the inverse Mellin kernel. The three boxes convolve multiplicatively, and the last factor is a positive three-translation operator. Consequently \(K\ge0\), is \(C^1\) and piecewise smooth, and has support \([1/R,1]\), where \(R=a^{733}<4.34\). Its arithmetic evaluations are algebraic on rational inputs by the distinct rational exponents and rational dilation coefficients, just as in [the conductor-three algebraic window](grh_chi3_narrow_algebraic_window_20261210.md). Its factors have zeros on their real-part lines \(\nu_j\), and the last factor has its polynomial roots on the unit circle, giving zeros on \(\Re s=\sigma\). Thus none erases a singularity in \(1<\Re s<\sigma\). The no-real-zero and Landau steps for beta in [the table-free proof](grh_chi4_table_free_resolvent_window_20261210.md#4-converse-and-archive-route) give the converse unchanged.

## 2. Certify an entire shifted budget with a polynomial

Write \(M_0=M(\sigma)>0\), \(w_j=\log A_j,\ v=\log B,\ L_0=\log R\). For \(s=\sigma+u-i\gamma,\ u\ge0\), denote each normalized box by \(F_j(u)\) and the normalized translation factor by \(J(u)\). At \(u=0\) use the bounds
\[
 |F_j(0)|\le\frac{2\sqrt{\sin^2(\gamma w_j/2)+\sinh^2((\nu_j-\sigma)w_j/2)}}{w_j|\gamma|},
 \quad
 |J(0)|=\frac{|\cos(\gamma v)+u_0|}{1+u_0}.
\]
In the interval calculation \(\sinh^2\) is zero for \(j=0\) and \(<1/4{,}000{,}000\) for the other two. Positivity of the normalized log measures gives **uniform** \(|F_j'(u)|\le w_j,\ |J'(u)|\le2v\). Hence replace each base modulus by its bound plus the indicated linear increment and multiply; summing yields a quartic upper envelope in \(u\) for the head. This avoids multiplying an unshifted numerical margin by a crude all-height derivative sum.

The head takes both signs of the 24 complete positive [LMFDB–Platt ordinates](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0) below \(T=58\), with the [database interval and completeness guarantee](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0/Reliability). The last is in \((56.934374,56.934375)\) and the next is above 58.1167. The [outward interval replay](../../04-computation/experiments/grh_chi4_narrow_shifted_window_20261210.js) uses intervals of width \(10^{-6}\) and gives the coefficient bounds
\[
               0.3391+2.53u+3.36u^2+2.06u^3+0.55u^4 .
\]
Cosines use an alternating Taylor enclosure and exact outward double-angle recurrence.

For the tail, the [Bennett–Martin–O'Bryant–Rechnitzer count](https://arxiv.org/abs/2005.02989) gives \(N(t)\le (t/\pi)\log(4t/(2\pi e))+3\log t\) for \(t\ge58\), counting both signs. Partial summation **subtracts** \(N(T)/T^3=48/T^3\), so \(\sum_{|\gamma|>T}|\gamma|^{-3}\) is at most
\[
       \frac{3}{\pi T^2}\left(\tfrac12\log\frac{4T}{2\pi e}+\tfrac14\right)
                +\frac{3\log T+1-48}{T^3}.
\]
The box bounds in the tail are \(2.000002/(w_j|\gamma|)\) at \(u=0\) and \(2.003/(w_j|\gamma|)\) for \(u\ge0\). The shifted box derivative is bounded by the latter times \(w_j+1/T\), by differentiating the exponential quotient. Since \(|J(u)|\le1\), the derivative bound for the whole tail uses the product envelope times \(L_0+3/T\). The replay gives tail mass \(<0.1245\), shifted slope \(<0.193\). The square term adds at most \(L_0/2\) to the slope. Altogether, on GRH,
\[
  \frac{\sum_\rho|M(\sigma+u-i\gamma)|-\tfrac12 M(\sigma+u)}{M_0}
     \le -0.036+3.46u+3.36u^2+2.06u^3+0.55u^4 .
\]

## 3. The earlier explicit cutoff

Write \(L=\log X\ge105\). Use the compact weighted explicit formula and integrate \(0\le u\le1\) with weight \(X^{-u}\) as in [the table-free beta criterion](grh_chi4_table_free_resolvent_window_20261210.md#3-from-the-spectral-budget-to-a-finite-cutoff).

* \(\|K\|_\infty<27M_0,\ \|vK'(v)\|_\infty<240M_0\). The normalized log density is a convolution of three probability densities and a positive three-tap measure. Its supremum is \(<2.85\) using the widest box and derivative \(<21\) by using variation \(<5.7\) of the widest box times supremum \(<3.64\) of the middle-width box. Bound the exponential multiplier by \(e^{(3/2)L_0}<9.03\) and differentiate it. The square error at \(u\le1\) is then at most \(260 M_0 X^{-\sigma-u}/L^3\) by integration by parts and [Axler's unconditional Chebyshev bound](https://math.colgate.edu/~integers/s52/s52.pdf): the logarithmic derivative of \(t^{-4-2u}K(X/t^2)\) is bounded by \(642M_0 t^{-4-2u}\).
* For \(k\ge3\), retain the prime weights rather than counting bases and multiplying by their maximal log. The elementary \(\vartheta(y)\le3y\) follows by comparing consecutive dyadic powers with \(\binom{2n}{n}\). Hence the total weight for all such powers is at most \(3\sum_{3\le k\le\log(RX)/\log2}(RX)^{1/k}\). The sum is at most \((RX)^{1/3}+2(L+2)(RX)^{1/4}\le2(RX)^{1/3}<4X^{1/3}\) for \(L\ge105\). Thus the higher-power error is at most \(324M_0 X^{-\sigma-u} e^{-L/6}\).
* The integrated \(u\ge1\) tail costs at most \(140M_0X^{-2}\), using \(RX<5X\) and \(\int_1^\infty\log p\,p^{-2-u}\,du=p^{-3}\). Trivial zero terms are nonpositive.

The \(j\)-th positive integrated moment costs at most \(j!/L^j\) after normalization by \(L\). This gives
\[
 \frac{L X^\sigma H(X)}{M_0}\le -0.036(1-X^{-1})
 +\frac{3.46}{L}+\frac{6.72}{L^2}
 +\frac{12.36+260}{L^3}+\frac{13.2}{L^4}
 +324e^{-L/6}+140Le^{-L/2}.
\]
The positive terms decrease from 105 onward. The replay checks the strict margin \(>1/500\) there, bounding the small adverse exponentials by powers of \(e>2.718\). The lost negative mass decreases too. This proves the claimed sign without assuming any zero estimate for zeta.
