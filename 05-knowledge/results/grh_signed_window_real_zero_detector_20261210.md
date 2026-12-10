# A signed prime-window GRH test that also detects real zeros

**Status:** Unconditional equivalence for each primitive real nonprincipal Dirichlet character. The test uses a sequence of fixed compact windows, not a universal single window or an explicit prime cutoff.

Let \(\chi\) be such a character and \(\sigma=3/2\). For integers \(n\ge2\) define
\[
 A=2^{n^2},\qquad w=\log A,\qquad
 \nu_j=\sigma+j/n^4\ (j=0,1,2),\qquad
 B_n(s)=\prod_{j=0}^2 \int_0^w e^{(\nu_j-s)t}\,dt .
\]
Let \(K_{+,n}(e^{-t})\) be the convolution of the three functions
\(e^{\nu_jt}\mathbf 1_{[0,w]}(t)\). Define the signed window and its Mellin transform by
\[
 \begin{aligned}
 K_n(v)&=K_{+,n}(v)-2^{\sigma-1/n}K_{+,n}(2v),\\
 M_n(s)&=\int_0^\infty K_n(v)v^{s-1}\,dv
       =B_n(s)(1-2^{\sigma-1/n-s}),\\
 H_n(X)&=\sum_p\frac{\chi(p)}{p^2}K_n(X/p).
 \end{aligned}
\]
The support is \([1/(2A^3),1]\) and \(K_n\) is \(C^1\). Each weight at a rational argument is algebraic: convolving exponentials with distinct rational exponents gives a linear combination of translates of the one-sided inverse Laplace transform of \(\prod_j(s-\nu_j)^{-1}\), an explicit sum of three exponentials by partial fractions. The translates have endpoints at integer multiples of \(w\), so evaluation uses rational powers of positive rational numbers. This applies in particular to integer \(X\) and prime \(p\).

**Theorem.** On GRH for \(L(s,\chi)\), for every sufficiently large \(n\), \(H_n(X)<0\) for all sufficiently large real \(X\). If this GRH fails, then for every sufficiently large \(n\), \(H_n(X)>0\) for infinitely many positive integers \(X\). Thus GRH is equivalent to eventual nonpositivity on the integers for infinitely many \(n\).

## 1. Forward sign, with no central nonvanishing assumption

Count nontrivial zeros with multiplicity and write \(r_0\) for the order of vanishing at \(1/2\). For a fixed \(n\), the [compact Dirichlet explicit formula](https://www.cs.uleth.ca/~kadiri/articles/explicit_zerofree_regions_for_dirichlet_l_functions.pdf) gives, on GRH,
\[
 -X^\sigma\log X\,H_n(X)
  =(\tfrac12+r_0)M_n(\sigma)
   +\sum_{\gamma\ne0}M_n(\sigma-i\gamma)e^{i\gamma\log X}+o(1).
\]
To see all terms, first insert \(\log p\,p^{-u}\) into \(H_n\). The von Mangoldt sum gives the negative of \(X^{-\sigma-u}\) times the shifted zero series with coefficients \(M_n(\sigma+u-i\gamma)\); the trivial zeros contribute \(O_n(X^{-2-u})\) uniformly in \(0\le u\le1\). Removing squares subtracts
\(\tfrac12 X^{-\sigma-u} M_n(\sigma+u)+o_n(X^{-\sigma-u})\) by the ordinary prime number theorem and partial summation, uniformly on \(0\le u\le1\); the finitely many primes dividing the conductor eventually lie outside the window. Higher powers contribute \(O_n(X^{-5/3-u}(\log X)^2)\), counting possible bases up to \((2A^3X)^{1/3}\). This uses neither RH for \(\zeta\) nor sign assumptions on the kernel. Integrate in \(u\) to remove the logarithm. The integrated \(u\ge1\) part is \(O_n(X^{-2})\), and the absolute zero series is summably dominated and uniformly continuous in \(u\) on \([0,1]\) in the sum of absolute differences. Thus \(\log X\int_0^1 X^{-u}\,du\to1\) gives the displayed formula, including \(r_0\) with the same sign as the square term.

The real square and central terms dominate for large \(n\). Indeed \(B_n(\sigma)\ge w^3\), and each of its three box factors at \(\sigma+u-i\gamma\), divided by that factor at \(\sigma\), has modulus \(\le3/(w|\gamma|)\) for \(\gamma\ne0\), \(0\le u\le1\). This follows from the exact numerator \(1-A^{\nu_j-s}\), from \(e^{(\nu_j-\sigma)w}<2\), and from the modulus of the denominator. The extra multiplier has modulus \(<2\) there. The fixed-character quantity \(S_3=\sum_{\gamma\ne0}|\gamma|^{-3}\) is finite by discreteness and the Dirichlet zero count. The noncentral series is bounded by \(54 B_n(\sigma)S_3/w^3\), whereas the central and square terms are at least \(B_n(\sigma)/(8n)\), since \(1-2^{-1/n}>1/(4n)\). The former is \(O_\chi(n^{-6})B_n(\sigma)\), giving a strict margin for all sufficiently large \(n\).

## 2. The signed converse

In the initial region \(\Re s<1\), absolute convergence gives the Mellin transform \(M_n(s)\sum_p\chi(p)p^{s-2}\). After subtracting finitely supported parts, this continues as
\[
 M_n(s)\log L(2-s,\chi)+\text{holomorphic terms}
\]
in \(1<\Re s<3/2\) away from zeros, with the logarithm continued from its Euler product. The higher prime-power series is absolutely and locally uniformly convergent for \(\Re s<3/2\). The zeros of \(B_n\) occur only on \(\Re s=\nu_j\); the extra factor has zeros only on \(\Re s=\sigma-1/n\).

If the integer tail were nonpositive, \(H_n'(X)=O_n(X^{-2})\) would give a nonpositive real tail \(F(X)=H_n(X)-C_n X^{-2}\) for a sufficiently large \(C_n\). Work with its Mellin transform over \(X\ge X_0\), so the correction is analytic for \(\Re s<2\). Landau's one-sign theorem forces a singularity at the real abscissa of convergence if it is finite (equivalently apply the real Laplace version to \(t=\log X\)). In particular, analyticity along the real axis up to height \(a\) makes the integral analytic throughout the half-plane \(\Re s<a\). See the [positive-kernel version of the converse](grh_chi4_table_free_resolvent_window_20261210.md#4-converse-and-archive-route).

* **No real zero in \((1/2,1)\).** A failure of GRH gives a nonreal zero \(\rho\) with \(1/2<\Re\rho<1\). Fix it and take \(1/n<\Re\rho-1/2\). The transform of the tail then has a genuine logarithmic singularity at \(2-\rho\) because neither factor vanishes there. The real-axis continuation is analytic through all real \(s<3/2\), using nonvanishing at \(1\), which contradicts Landau's conclusion.
* **A real zero in \((1/2,1)\).** Let \(\beta\) be the largest, with multiplicity \(r\), and let \(s_0=2-\beta\). Choose \(1/n<\beta-1/2\). On the real axis \(L(t,\chi)>0\) for \(t>\beta\): it is positive above \(1\) by the Euler product, and cannot change sign without a zero. Hence \(\log L(2-s,\chi)=r\log(s_0-s)+O(1)\) as \(s\uparrow s_0\). Now \(B_n(s_0)>0\) but \(1-2^{\sigma-1/n-s_0}<0\). Accordingly the transform tends to **positive infinity**. Landau and analyticity along all real \(s<s_0\) imply that the tail integral converges for real \(s<s_0\); as the transform of a nonpositive tail, it is nonpositive there. This is a contradiction, regardless of the locations of the nonreal zeros.

In either case every sufficiently large \(n\) fails eventual integer nonpositivity. The extra dilation is doing more than changing the bandwidth: it reverses the sign of the logarithmic blow-up at a real exceptional zero, while preserving the square bias on the critical line. The argument does not assert existence or absence of any real exceptional zero.
