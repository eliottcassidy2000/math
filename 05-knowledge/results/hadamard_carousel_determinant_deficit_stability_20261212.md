# Stability from the carousel determinant deficit

This follows the [exact extremal determinant](hadamard_carousel_hamilton_determinant_exact_20261212.md) and the seminar's [balanced norm stability](kaczynski_carousel_norm_stability_and_even_matching_extremizer_20261212.md). Let \(a=2/\pi\), \(0<t\le1\) be fixed, and \(E=\log R_{\rm car}(t)-\log R_K(t)\). Here kernel distance means entrywise \(L^1\) distance to the nearest uniform carousel pullback.

## A power-law converse, without assuming a rank bound

Put \(\eta=1-\|K\|^2/a^2\). For every odd integer \(m\ge3\), the \(m\)-term in the determinant logarithm bounds \(E\) below, since all other moment deficits are nonnegative. To estimate its deficit, put \(b_j=[(2j-1)^{-2}]\) for \(j\ge1\). For eigenvalues \(a^2 z_j\) of \(-K^2\), one per rotation plane, \(z_j\le1-\eta\). In particular
\[
\sum_j z_j^m\le(1-\eta)\sum_j z_j^{m-1}
\le(1-\eta)\sum_j b_j^{m-1}.
\]
The last inequality is the all-even-moment theorem at exponent \(2m-2\). Since the top component of the carousel is \(b_1=1\),
\[
\sum_j b_j^m-\sum_j z_j^m
\ge\eta-\sum_{j\ge2} b_j^{m-1}.
\]
For \(m\ge3\), \(\sum_{j\ge2} b_j^{m-1}\le C\,3^{-2(m-1)}\), with \(C=\sum_{j\ge2}(3/(2j-1))^4\). Choose the smallest odd \(m\ge3\) for which this is at most \(\eta/2\). It is \(\log(1/\eta)/(2\log3)+O(1)\). The \(m\)-term gives the **proved** estimate
\[
E\ge \frac{(ta)^{2m}}{m}\eta
\ge c_t\frac{\eta^{\gamma(t)}}{\log(2/\eta)},\qquad
\gamma(t)=1+\frac{\log(\pi/(2t))}{\log3}.
\]
For \(\eta\) bounded away from zero, fixing a sufficiently high odd moment already bounds \(E\) away from zero. Combining with balanced norm stability gives \(L^1\) distance \(O_t((E\log(2/E))^{1/(2\gamma(t))})\). At full bias the power \(1/(2\gamma(1))\) is about \(0.35435\).

## Exact quadratic loss on the short-arc reversal

Let \(\delta\) be an angle in radians, and reverse the carousel orientation on pairs with wrapped angle in \((-\delta,\delta)\). This rotation-invariant skew sign kernel is balanced. It has one nonnegative squared singular value per positive circular frequency \(k\), with \(B=4/\pi^2\):
\[
 s_k'=\begin{cases}
 (B/k^2)\cos^2(k\delta),& k\text{ odd},\\
 (B/k^2)(1-\cos(k\delta))^2,&k\text{ even}.
 \end{cases}
\]
Write \(s_k=B/k^2\) for odd \(k\), and \(s_k=0\) for even \(k\). Both kernels are saturated, so \(\sum s_k=\sum s_k'=1/2\); the linear term of the determinant cancels **exactly**. With \(h(s)=\operatorname{atanh}(t^2s)-t^2s\), the deficit is \(2\sum_k[h(s_k)-h(s_k')]\). At fixed odd \(k\), \((s_k-s_k')/\delta^2\to B\), and at fixed even \(k\), \(s_k'/\delta^2\to0\). Both quotients are bounded uniformly in \(k,\delta\), while \(h'\) on the relevant segments is \(O_t(k^{-4})\). Dominated convergence therefore gives
\[
\lim_{\delta\to0} \frac{E}{\delta^2}
=2B\sum_{\substack{k\ge1\\k\ {\rm odd}}}
\frac{t^6(B/k^2)^2}{1-t^4(B/k^2)^2}>0.
\]
Thus the example has a genuinely quadratic determinant deficit, not just a quadratic norm deficit. Together with the seminar's spectral \(L^1\) lower bound for this family under arbitrary carousel relabeling, this rules out a uniform determinant-stability exponent better than \(1/2\).
