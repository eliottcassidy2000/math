# Borsuk dual transfer: price each erased pair at the point's actual radius

December 11, 2026. Combine [Shannon's barycentric identity](shannon_borsuk_exact_barycentric_chord_transfer_20261211.md), the trace-mass charging in [Euler's seminar proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796955361890119), and the previously certified nonunit margins. The sum of the two smallest defect eigenvalues can be as large as **\(7.12\cdot10^{-7}\) at \(r\ge0.38990\)** or **\(1.424\cdot10^{-5}\) at \(r\ge0.38995\)**. The large-radius part \(r\ge0.39000\) is already [rank-free](hadamard_borsuk_rank_free_039_exact_midpoint_optimizer_20261211.md); these new allowances are for the complementary near-rank-two band.

Write \(C,C'=C-E\succeq\gamma I\), \(\gamma=.27\), and use the old contact masses \(.1619\le\lambda_i\le.2202\). Define the unweighted edge sum \(B=\sum_{i<j}E_{ij}\) and trace mass \(S=\sum_{i<j}E_{ij}(\lambda_i+\lambda_j)\), so \(B\le S/.3238\) and \(a=\|E\|_{\rm op}\le B\). The geometric retraction supplies \(S<7.09\epsilon\), and \(0\le r'-r\le .2202S+S^2/.27\). Below \(r=.39\) and for \(S\le.000102\), this gives \(r'<.3901\). The retracted blocks are principal submatrices of \(C\), so \(C'\succeq\gamma I\).

## Two one-sided prices instead of one absolute norm

Under \(q_i=Lp_i+t_0\), old feasible \(x\) goes to \(z=L^{-\mathsf T}x\). For each zero-sum vector \(v\), the two quadratic forms \(v^TCv,v^TC'v\) are the squared norms of corresponding old and new differences. On an erased pair, \(-2v_i v_j\le\|v\|^2\); the *positive* sign has a better bound:
\[
2v_iv_j\le (v_i+v_j)^2/2,\qquad
\|v\|^2\ge (v_i+v_j)^2(1/2+1/3).
\]
The complement has three coordinates whose sum is \(-v_i-v_j\). Thus
\[
 (1-.6 B/\gamma)I\preceq L^{\mathsf T}L\preceq (1+B/\gamma)I.
\]
Only the better left bound governs nonexpansion. The right bound governs minimum retained chord length.

## Use the same point radius in error and contraction

Put \(T=\|x\|^2\) and write its old affine coordinates as \(\alpha=\lambda+y\). Then \(y\) is zero-sum and \(y^TCy=T\). For a pair with total contact mass \(m=\lambda_i+\lambda_j\),
\[
 \frac{|\alpha_i+\alpha_j|}{2}
 \le m/2+\sqrt{10T/9}.
\]
Indeed the indicator of the pair projects to the zero-sum subspace with squared norm \(6/5\). In Shannon's shared squared-distance error identity, use \(\alpha_i\alpha_j\le[(\alpha_i+\alpha_j)/2]^2\) and keep the **same** \(m\) that the pair pays in \(S\). If \(\delta\) is the change in affine coordinates, \(\delta^TC'\delta\le a^2/(2\gamma^2)\), since \(\alpha^TC\alpha=T+U\le1/2\). For \(S\le.000102\), every contact error is at most \(K(T)S\), where
\[
 K(T)=\max_{m\in\{.3238,.4404\}}\frac{2}{m}(m/2+\sqrt{10T/9})^2+.00668 .
\]
The maximum occurs at an endpoint because the mass expression is convex in \(m\).

Set \(k=1-4.18S\). For \(d_i=\|z-q_i\|\), exact expansion gives
\[
 \|kz-q_i\|^2=k d_i^2+(1-k)r'-k(1-k)\|z\|^2 .
\]
Since \(\|z\|^2\ge T/(1+B/\gamma)\), the slack factor \(1-r'+k\|z\|^2\) is at least \(.6099+.9983T\). For either endpoint \(m\), the first term of \(K(T)\) divided by this factor is increasing for \(0\le T\le.39\): as a function of \(u=\sqrt T\) its derivative has the sign of \(\sqrt{10/9}(.6099)-.9983(m/2)u>0\). Evaluate this ratio at .39 using \(\sqrt{13/30}<.658281\), and bound the remaining ratio by \(.00668/.6099\). For both endpoints the sum is less than 4.18. Hence \(kK(T)S<(1-k)(1-r'+k\|z\|^2)\) when \(S>0\), and all transferred contact distances are at most one. At \(S=0\) nothing changes.

Also \(k^2\le1-.6 B/\gamma\), since \(2(4.18)-(4.18)^2(.000102)>.6/(.3238\gamma)\). Therefore the common map is nonexpansive and preserves the circumball condition. Nearest-cell halfspaces are preserved exactly by the dual map and by the scalar contraction. Finally, the length of a transferred unit chord is at least
\[
 \frac{1-4.18S}{\sqrt{1+B/\gamma}}
 \ge 1-\left(4.18+\frac{1}{2(.3238)\gamma}\right)S
 \ge 1-9.9S.
\]
Now \(9.9(7.09)(7.12\cdot10^{-7})<.00005\) and \(9.9(7.09)(1.424\cdot10^{-5})<.001\). The transferred squared lengths strictly exceed the two certified exact-model thresholds .9999 and .998, respectively, which rules out an original unit chord. All numerical comparisons above follow by rational cross multiplication, including the square-root comparison by squaring.

The two gains use different views of the same deleted edges: for the metric, a zero-sum chord can see only three-fifths of the positive edge price; for the point, affine pair mass and radius travel through the same inequality. The negative chord price cannot use the three-fifths bound: the two pair coordinates may have opposite signs and all others may vanish.
