# One algebraic sign test for a finite family of Dirichlet GRHs and RH

**Exact equivalence, not a proof of GRH or RH.** Fix finitely many primitive nonprincipal Dirichlet characters, real or complex, with positive rational weights \(a_\chi\). Optionally include \(\zeta\) with a positive rational weight \(a_0\); otherwise put \(a_0=0\). There is an explicit sequence of finite algebraic prime-power tests \(T_n(N)\) such that simultaneous GRH for the chosen \(L\)-functions (and RH if \(a_0>0\)) is equivalent to eventual \(T_n(N)\le0\) at the integers for infinitely many \(n\). On the simultaneous hypothesis every sufficiently large window index works; if any hypothesis fails, every sufficiently large window index has infinitely many violating integers.

The ingredients are a signed dilation that detects real exceptional zeros, a deterministic algebraic bias that does not depend on whether the characters are real, and an algebraic centering of the \(\zeta\) pole. In particular, one scalar sequence can test the full family modulo a fixed modulus, using the primitive inducing characters plus \(\zeta\), not one test per character.

## 1. The arithmetic measurements

Use the [signed real-character kernel](grh_signed_window_real_zero_detector_20261210.md), but take the three box exponents to be \(\nu_j=\sigma+j/n^4,\ j=1,2,3\), where \(\sigma=3/2,\ A=2^{n^2},\ w=\log A\):
\[
 B_n(s)=\prod_{j=1}^3\int_0^w e^{(\nu_j-s)t}\,dt,\qquad
 M_n(s)=B_n(s)(1-2^{\sigma-1/n-s}).
\]
Its inverse \(K_n\) is the same difference of a convolved box kernel and its dilation at \(2y\), with support in \([1/(2A^3),1]\). The value \(M_n(\sigma)\) is now positive **algebraic**, since all three denominators \(\nu_j-\sigma\) are nonzero rational numbers and the exponential endpoints are rational powers of \(A\). Likewise \(K_n(y)\) is algebraic at positive rational \(y\).

For \(m\ge2\) set \(k_m=\lfloor\log_2 m\rfloor\), \(z_m=(m-2^{k_m})/(m+2^{k_m})\), and
\[
 D_m=2\sum_{j=0}^{k_m}
       \frac{k_m\,3^{-(2j+1)}+z_m^{\,2j+1}}{2j+1}.
\]
These positive rationals satisfy \(D_m=\log m+O(m^{-2})\). Indeed \(z_m\in[0,1/3)\), the infinite sums evaluate to \(k_m\log2+\log(m/2^{k_m})\), and the tail is \(O((k_m+1)9^{-k_m})=O(m^{-2})\).

For integers \(N\ge2\) use
\[
 \begin{split}
 T_n(N)={}&\sum_{p,\ j\ge1}
       \frac{a_0+\sum_\chi a_\chi\Re(\chi(p)^j)}{j\,p^{2j}}
                       K_n(N/p^j)\\
    &-a_0\sum_{m\ge2}\frac{K_n(N/m)}{m^2 D_m}
      -\frac{M_n(\sigma)}{N^\sigma D_N}.                  \tag{1}
 \end{split}
\]
All sums are finite in the indicated support. Since Dirichlet-character values are roots of unity or zero, this is an exact comparison of real algebraic numbers. The power coefficient \(1/j\) is essential: inserting \(\log(p^j)\) turns it into \(\log p\), whereas taking its Mellin transform produces Euler logarithms directly.

## 2. Forward implication

For the analysis let \(F_n(X)\) denote the expression with the same prime-power sum, with the discrete center replaced by
\[
             C_n(X)=\int_2^\infty \frac{K_n(X/t)}{t^2\log t}\,dt,
\]
and \(D_N\) in the last term replaced by \(\log X\) for real \(X\ge2\).
For \(X=N\), \(T_n(N)=F_n(N)+O_n(N^{-2})\). In fact replacing \(D_m\) by \(\log m\) contributes \(O_n(N^{-3})\), and the sum-integral discrepancy is \(O_n(N^{-2})\) by integrating the absolute derivative of \(K_n(X/t)/(t^2\log t)\) over its compact support. The last-term difference is smaller.

Use \(\log(p^j)\,p^{-ju}\) in the prime-power sum of (1), the corresponding \(\log t\,t^{-u}\) in the continuum term, and integrate over \(u\ge0\). The [compact explicit formula](https://www.cs.uleth.ca/~kadiri/articles/explicit_zerofree_regions_for_dirichlet_l_functions.pdf) gives, in the weighted sum, the zero terms \(-X^{\rho-2-u}M_n(2+u-\rho)\). The zeta pole term, if present, is exactly canceled for \(X\ge2\) at every \(u\), since the weighted continuum integral is \(X^{-1-u}M_n(1+u)\). Trivial terms are \(O_n(X^{-2-u})\) on \(0\le u\le1\); the integrated tail \(u\ge1\), before or after continuum subtraction, is \(O_n(X^{-2})\) by the support and bounded weights. For complex \(\chi\) take the average of the formulas of \(\chi\) and \(\bar\chi\).

On simultaneous GRH write \(\{\gamma\}\) for the combined list of ordinates from these explicit formulas, including \(a_0\) times the zeta list when needed, with additive nonnegative weights \(b_\gamma\). Let \(r=b_0\). Uniform absolute summability of the shifted coefficients on \(0\le u\le1\) and continuity at \(u=0\) give
\[
 -X^\sigma\log X\,F_n(X)
   =(1+r)M_n(\sigma)
       +\sum_{\gamma\ne0} b_\gamma M_n(\sigma-i\gamma)e^{i\gamma\log X}
       +o(1).
\]
Here \(1\) in \(1+r\) is the deterministic last term of (1), not a prime number theorem bias. For the fixed family, \(\sum_{\gamma\ne0} b_\gamma|\gamma|^{-3}<\infty\). The normalized bound on each box is \(3/(w|\gamma|)\) as before, now with \(e^{3w/n^4}<2\) for \(n\ge2\). Thus the noncentral sum is \(O_{\rm family}(B_n(\sigma)/n^6)\), while \(M_n(\sigma)>B_n(\sigma)/(4n)\). For all large \(n\) the strict sign follows even after \(O_n(N^{-2})\) discretization, since \(N^{-2}=o(N^{-3/2}/\log N)\). No prime number theorem is needed for the deterministic bias.

## 3. Converse and the real-axis pole cancellation

For \(\Re s<1\), the prime-power Mellin transform is exactly
\[
 M_n(s)\left[a_0\log\zeta(2-s)+
 \sum_\chi \tfrac{a_\chi}{2}\{\log L(2-s,\chi)+\log L(2-s,\bar\chi)\}\right].
\]
The Mellin transform of \(C_n\) in that region is \(M_n(s)J(s)\) with \(J(s)=\int_2^\infty t^{s-2}/\log t\,dt\). The identity \(J'(s)=2^{s-1}/(1-s)\) shows \(J(s)+\log(1-s)\) extends holomorphically across \(1\). This cancels the logarithmic singularity of \(\log\zeta(2-s)\) at \(1\) exactly, and \(J\) has no other local singularities. The deterministic last term, integrated over \(X\ge2\), is holomorphic for \(\Re s<\sigma\).

If the integer tail in (1) is nonpositive, \(F_n'(X)=O_n(X^{-2})\) and the discretization bound imply \(F_n(X)-C X^{-2}\le0\) for all sufficiently large real \(X\) and some \(C\). The derivative bound follows by differentiating the compact finite window; each prime power has a unique prime base, and the continuum and deterministic terms obey the same derivative bound. Tail truncation and the \(CX^{-2}\) correction contribute no singularities in \(1<\Re s<\sigma\). Apply [Landau's theorem for the Mellin transform of a one-signed tail](grh_signed_window_real_zero_detector_20261210.md#2-the-signed-converse).

If no chosen function has a real zero in \((1/2,1)\) and any hypothesis fails, take one nonreal zero \(\rho\) with \(1/2<\Re\rho<1\), using the functional symmetry. For all sufficiently large \(n\), \(1<\Re(2-\rho)<\sigma-1/n\), so \(M_n\) does not vanish there and the logarithmic singularity survives: multiplicities from all participating logarithms add with positive weights. But there is no real-axis singularity before \(\sigma\), contrary to Landau.

Otherwise let \(\beta\) be the largest real zero in \((1/2,1)\) across the family. The log sum after subtracting \(a_0J(s)\) is \(b\log(2-\beta-s)+O(1)\) on the real approach from below, with \(b>0\) the weighted multiplicity. This is true for a complex pair as well, since the sum of conjugate logarithms there is \(2\log|L(2-s,\chi)|\) on continuation from the Euler product. For \(n\) large \(M_n(2-\beta)<0\). The tail transform therefore tends to \(+\infty\), although Landau and real analyticity before \(2-\beta\) imply it is the convergent integral of a nonpositive function there. This contradiction proves the assertion in the real-zero case too.

Archive routes: [S203](../../00-navigation/S203.md) motivates keeping one common certificate over a specified family; [S229](../../00-navigation/S229.md) suggests subtracting the exact singular defect before applying the real-axis test; [S270](../../00-navigation/S270.md) suggests separating the exact arithmetic query from the analytic model. Imprimitive characters add only Euler-factor zeros on \(\Re s=0\), so the primitive inducing functions suffice for a fixed-modulus statement. The width depends on the chosen index, and the proof supplies no universal width or an effective cutoff for all families.
