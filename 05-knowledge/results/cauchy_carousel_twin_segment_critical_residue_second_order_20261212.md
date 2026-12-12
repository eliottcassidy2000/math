# Second-order relative residue at the moving carousel pole

2026-12-12. In [Hardy's critical window](hardy_carousel_twin_segment_critical_pole_and_residue_20261212.md) for the aligned carousel twin segment, put \(a=\pi/2\), \(n=2m\) with \(m\) odd, and \(q=s(1-s)\). Write \(P_s(t)=(p_s-t)R_s(t)\), defined continuously at its pole. The relative regularized residue has the uniform expansion
\[
\log\frac{P_0(t)}{P_s(t)}
=\frac{a^2q}{m}
-\frac{(3a^2+a^3\tanh a)q}{m^2}
+o_K(q/m^2),\qquad |t-a|\le K/m^2 .
\]
Here each board is regularized by its own pole. The expansion separates the singular top line from the finite remainder; taking \(t\to a\) in the fixed-bias determinant correction without subtracting the top line would diverge.

**Top regularized factor.** The removed factor is \(F(p,t)=(p^2+t^2)/(p+t)\). At \(p=t=a\), the derivative of \(\log F\) in \(p\) is \(1/(2a)\). Hardy's pole shift is \(p_s-p_0=a^3q/m^2+O(q/m^4)\) by Taylor expansion of the exact split. Hence the contribution to the endpoint-minus-segment log ratio is \(-a^2q/(2m^2)+O_K(q/m^4)\).

**Nonleading quadratic term.** The full normalized quadratic moment deficit counting both signs is exactly \(q/m\) by the optimal edit alignment. The removed large mode contributed \(2(\Lambda^2-(\Lambda\alpha)^2)=4q/m^2+O(q/m^4)\), where \(\Lambda=\cot(a/m)/m\) and \(\alpha=(1+\sqrt{1-4q\sin^2(a/m)})/2\). Therefore the remaining quadratic contribution is \(a^2q/m-4a^2q/m^2+O_K(q/m^3)\).

**Higher moments with the top line removed.** The small top-block scale is \(O(q/m^2)\), negligible here. Use the [fixed-bias split estimate](cauchy_carousel_twin_segment_exact_moment_prices_20261212.md) for the remaining positive odd frequencies \(\ell\ge3\) and their negative partners. Since their limiting scale is \(1/(a\ell)\), they stay uniformly pole-free in the window; the same dominated-convergence argument now works at \(t=a\). The contribution, after multiplying by \(m^2/q\), tends to
\[
4a^2\sum_{\ell\ge3,\ \ell\ {\rm odd}}\frac1{\ell^4-1}
=4a^2\left(\frac38-\frac{a\tanh a}4\right).
\]
For the last equality split the summand as \(\frac12((\ell^2-1)^{-1}-(\ell^2+1)^{-1})\). The first sum telescopes to \(1/4\), and the second is \(a\tanh(a)/2-1/2\) by the logarithmic derivative of the odd cosh product. The split bound \(4kq\sin^2\theta\) makes the error uniform in the segment parameter, including as \(q\to0\); when \(q=0\) the ratio is exactly one. Adding the three coefficients gives the claimed formula.

For a numerical scale check at \(q=1/5,\ t=a+(2m^2)^{-1}\), the scaled second residual is −10.8743, −10.9413, −10.9538, −10.9553 at \(m=21,101,501,1001\), approaching −10.956888. The analytic expansion above, not the numerical check, gives the result. It is about finite spectral interpolation, not Hamilton counts. The current archival seam/residual/boundary methods are retained as in the fixed-bias note.
