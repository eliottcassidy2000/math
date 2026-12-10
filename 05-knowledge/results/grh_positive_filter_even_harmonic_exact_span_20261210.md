# A shortest rationally approximable safe packet for every even-harmonic pair

**PROVED** Fourier extremum and rational approximation; GRH prime-sign applications remain **CONDITIONAL**. This extends the [first/fourth sharp window](grh_positive_filter_first_fourth_harmonics_sharp_span_20261210.md) to \(\{\gamma,2m\gamma\}\) for all integers \(m\ge2\). The shortest packet is a symmetric four-point measure. Its outer mass is strictly larger than its inner mass, so one can rationalize it while retaining individual critical-line safety; the [paired-sign workaround](quadratic_grh_twin_rational_filters_retuned_clusters_20261210.md) is not needed for these particular pairs.

## Exact cost

Set \(k=1/(2m)\). Define \(v_m\in(\pi/2,\pi)\) as the unique solution of
\[
 \sin(v_m)\sin(kv_m)+k\cos(v_m)\cos(kv_m)=0,
 \qquad R_m=-\frac{\cos v_m}{\sin(kv_m)}.
\]
Let \(z_m\in(0,\pi/2)\) be the unique solution
\[
 \frac{\cos z_m}{\sin(k z_m)}=R_m.
\]
The shortest length is
\[
 L_m=\frac{\pi+z_m/m}{\gamma}.
\]
Write \(a=\pi/2+kz_m\) and \(\beta=\pi/2-kv_m\). Up to translation, the unique measure achieving the bound places equal masses within each of the pairs \(\pm a/\gamma\) and \(\pm\beta/\gamma\), with outer and inner total masses proportional to \(\sin(kv_m)\) and \(\sin(kz_m)\) respectively. When \(m=2\) this is the unequal four-point packet already obtained by a quartic dual; at \(m=1\) the consecutive pair instead has a central atom.

### Proof

Center the candidate interval and scale \(\gamma\) to 1. With \(\theta\) the argument, use the coordinate \(u=2m(\pi/2-|\theta|)\). As long as \(|\theta|\le\pi/2+k z_m\), this gives \(-z_m\le u\le m\pi\),
\[
 \cos\theta=\sin(ku),\qquad (-1)^m\cos(2m\theta)=\cos u .
\]
The maximum of \(-\cos u/\sin(ku)\) for \(0<u\le m\pi\) is attained uniquely at \(v_m\). For \(u\le\pi/2\) this ratio is nonpositive. For \(\pi\le u\le m\pi\) it is at most \(1/\sin(k\pi)\) by monotonicity of the denominator, and this is less than the maximum on \((\pi/2,\pi)\). On that interval the numerator controlling the derivative of the ratio is \(\sin u\sin(ku)+k\cos u\cos(ku)\). It is positive at \(\pi/2\), negative at \(\pi\) for \(m\ge2\), and its derivative is \((1-k^2)\cos u\sin(ku)<0\). This gives uniqueness. Also \(\cos z/\sin(kz)\) is strictly decreasing from infinity to zero on \((0,\pi/2)\), giving \(z_m\).

Consequently the centered function
\[
 D(\theta)=(-1)^m\cos(2m\theta)+R_m\cos\theta
\]
is nonnegative on \([-a,a]\) and has only four zeros, \(\pm a,\pm\beta\). On the \(u\ge0\) side this follows from the maximum ratio; on \(u<0\) use the decreasing ratio at \(z=-u\). Any measure killing both frequencies integrates \(D\) to zero, so these four points exhaust its support. A shorter centered interval loses the endpoints and leaves only the two interior points, where \(\cos\theta>0\); it cannot kill frequency 1. At equality the cosine moment at 1 determines the pair masses given above, and the other cosine moment follows from the dual equality. The sine equations uniquely force equal masses inside both pairs. In fact \(\sin(2m a)=(-1)^m\sin z_m\) and \(\sin(2m\beta)=(-1)^{m+1}\sin v_m\) have opposite signs, whereas both \(\sin a,\sin\beta\) are positive. The two sine columns are therefore independent.

## One rational filter can preserve the converse

The outer pair has more mass because \(v_m>\pi/2>z_m\). By the [outer-mass safety condition for symmetric packets](grh_near_harmonic_exact_filter_critical_line_safety_20261210.md), if \(A>B>0\) and \(a>\beta>0\), the centered transform \(A\cos(a z)+B\cos(\beta z)\) has only real Fourier zeros. Thus all Mellin zeros lie on the corresponding critical line. This persists under preserving the symmetry and strict inequalities, with no assumption about the ratio of the two radii.

For an explicit rational approximation, translate the optimal knots to \((0,a-\beta,a+\beta,2a)/\gamma\). Choose rational squares \(d>1,f>1\) with \(\log d\) close to \((a-\beta)/\gamma\) and \(\log f\) close to \(2\beta/\gamma\). The dilation knots \(1,d,df,d^2f\) give exact log-symmetry. Choose positive rational pair masses summing to one, with outer mass larger, and tilt the coefficients by the \(3/2\) powers of these knots. They remain rational. This approximates both oscillatory zeros and the span arbitrarily closely, without introducing any off-line Mellin zero. The converse in the [quantitative quadratic criterion](quadratic_grh_rational_geometric_filters_window_bound_20261210.md) therefore remains valid with one sign. At approximate ordinate reports, the elementary log-knot phase Lipschitz bound continues to apply. No existence of any such cluster among actual Dirichlet zeros is asserted.

## Large even harmonic

Let \(v_*\in(\pi/2,\pi)\) solve \(v_*\sin v_*+\cos v_*=0\), set \(R_*=-\cos(v_*)/v_*\), and let \(z_*\in(0,\pi/2)\) solve \(F(z_*)=R_*\), where \(F(z)=\cos z/z\). Then
\[
 L_m=\frac1\gamma\left(\pi+\frac{z_*}{m}
                 +\frac{D_*}{m^3}+O(m^{-5})\right),
 \qquad
 D_*=\frac{R_*(v_*^2-z_*^2)}{24F'(z_*)}<0 .
\]
Indeed for bounded nonzero \(u\),
\[
 \frac{k}{\sin(ku)}=\frac1u\left(1+\frac{k^2u^2}{6}+O(k^4)\right).
\]
The maximizing \(v_m\) is \(v_*+O(k^2)\) by the simple critical point, since the derivative of \(v\sin v+\cos v\) at \(v_*\) equals \(v_*\cos v_*\ne0\). Its motion changes the top value only at order \(k^4\) after extracting the leading term. Apply the same expansion to the strictly decreasing \(F\) at \(z_*\) to obtain the displayed coefficient. Numerically \(v_*\approx2.7983860458\), \(z_*\approx1.1671646772\), \(D_*\approx-0.0842736961\). Separate single-ordinate packets cost \((\pi+\pi/(2m))/\gamma\), so the saving in the correction term is asymptotically \((\pi/2-z_*)/(m\gamma)\).

**Next tests:** several sparse even harmonics in one packet, and globally optimal safe filters away from integer frequency ratios. Odd integer ratios alone are simpler: a two-point antipodal packet of span \(\pi/\gamma\) kills both, already optimal for the first frequency.
