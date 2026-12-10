# Explicit rotated-simplex gains in every even dimension

The [four-dimensional spherical-shell proof](lagrange_borsuk_spherical_shell_rotated_cones_gap_20261210.md) and the [fractional footprint count](https://github.com/eliottcassidy2000/math/commit/9e173dbe) extend quantitatively to all even \(d\ge4\). This gives explicit dependence on dimension for the near-critical small-ball cover; it does not optimize the four-dimensional numerical bound or solve Borsuk in higher dimensions.

Put \(n=d+1\), \(k=d/2\),
\[
 R_0^2=\frac{n+1}{4n},\qquad L=\frac12\binom nk,\qquad
 \xi=\frac{\alpha^2}{200n^5L^2},\qquad 0<\alpha\le1/10 .
\]
If \(X\subset\mathbb R^d\) has diameter at most one and lies in a ball of squared radius \(R_0^2+\xi\), a Haar-random rotation of the \(n\) centered simplex cones has, with probability at least \(1-\alpha\), **all squared cell diameters at most \(1-\xi\)**. Ties can be assigned arbitrarily. Here \(R_0\) is the radius at which the full ball's even-dimensional simplex-cone diameter is one. The factor \(L=\frac12\binom nk\) is a fractional monitoring cost, not a count of independent mark trials.

## A dimension-dependent shell estimate

For compact \(C\subset S^{d-1}\) let \(f(u)=\max_{c\in C}u\cdot c\), and use \(\beta=(d-3)/2\). The spherical Voronoi radial argument in the four-dimensional proof works with polar weight \(\sin^{d-2}\theta\), giving
\[
 \Pr\{v_-\le f(u)\le v_+\}
 \le \frac{\int_{v_-}^{v_+}(1-v^2)^\beta\,dv}
           {\int_{v_+}^1(1-v^2)^\beta\,dv}.
\]
The center's radial segment in its Voronoi cell runs from zero to its first boundary, so along every ray reaching the shell its inner cap contributes at least the same denominator; finite nets handle compact \(C\).

Take \(\kappa=(n-1)/(n+1)\), \(v_\pm=\kappa\pm\delta\) and \(0<\delta\le1/(100n^2)\). The last ratio is at most
\[
 \frac{2\delta(\beta+1)}{1-v_+}
 \left(\frac{1-v_-^2}{1-v_+^2}\right)^\beta
 \ \le\ 2n^2\delta .
 \tag{1}
\]
Indeed the denominator integral is at least \((1-v_+^2)^\beta(1-v_+)/(\beta+1)\); \(1-v_+\ge1/n\), and the quotient inside the power is at most \(1+4n\delta\). Thus the power is at most \(e^{2n^2\delta}<2\), while \(2(\beta+1)\le n\).

## Quantitative balanced-sign stability

Close the set and center its containing ball. Until the final step denote the squared-radius excess by \(\varepsilon\), and consider a possible same-cone pair with squared distance at least \(1-\zeta\). Put \(\eta=\varepsilon+\zeta\) and assume \(\sqrt\eta\le1/(100n^{3/2})\).

For the unit-edge centered simplex let its vectors be \(v_i\), with squared norm \(a_0=(n-1)/(2n)\), sum zero and frame \(\sum v_i v_i^{\mathsf T}=I/2\). In a same-cone pair \(x,y\) in the \(i\)-th cone put
\[
 m=(x+y)/2,\quad h=(x-y)/2,\quad M=\|m\|^2,\quad H=\|h\|^2,
 \quad a=\|m_\perp\|,\quad c=v_i\cdot h ,
\]
where the perpendicular part is relative to \(v_i\). Let \(g_j=(v_i-v_j)\cdot m,\ z_j=(v_i-v_j)\cdot h\). Cone membership gives \(g_j\ge |z_j|\). The exact frame estimate is
\[
 0\le\frac1n\sum_j(g_j^2-z_j^2)
               =\frac12M-\frac{H}{2n}-a_0a^2-c^2\le\frac\eta2 .
\]
For the upper bound use \(H\ge(1-\zeta)/4\) and \(M+H\le R_0^2+\varepsilon\). In particular \(a\le\sqrt{5\eta/4}\), \(M\in[(1-\zeta)/(4n),1/(4n)+\eta]\), and both endpoint squared norms lie in \([R_0^2-\eta,R_0^2+\eta]\): their sum is at least \(2H(1+1/n)\).

Let \(m_0=v_i/(2\sqrt{na_0})\), and \(g_0=1/(2\sqrt{2(n-1)})\). The radial part of \(m-m_0\) has norm at most \(3\sqrt n\,\eta\), by taking the difference of the squared lengths (at most \(3\eta/2\)) and using the denominator \(1/(2\sqrt n)\). The sign is nonnegative since the \(i\)-th inner product realizes the largest of a list summing to zero. Therefore \(g_j\ge g_0/2\) for \(j\ne i\) in the stated range of \(\eta\); the simplex frame also gives
\[
 \|(g_j-g_0)_{j\ne i}\|_2\le a/\sqrt2+(3n/\sqrt2)\eta,\qquad
 \sum_{j\ne i}(g_j-|z_j|)\le3n^{3/2}\eta .
\]
For the first inequality the squared norm is exactly \(\tfrac12\|m-m_0\|^2+n(v_i\cdot(m-m_0))^2\). For the second, divide the total squared gap by \(g_0/2\), using \(g_0\ge1/(3\sqrt n)\).

The signs of the \(n-1=2k\) nonzero \(z_j\)'s split evenly: the absolute deviation of their signed sum from \(g_0\) times their sign imbalance is at most \(\sqrt{n}\|(g_j-g_0)_{j\ne i}\|_2+3n^{3/2}\eta\), whereas the sum itself is \(nc\). The sum of these error bounds is less than \(2g_0\) when \(\sqrt\eta\le1/(100n^{3/2})\). For instance it is bounded by \((0.8\sqrt n+n/\sqrt2)\sqrt\eta+6n^{3/2}\eta < 1/(20\sqrt n)\). Each \(z_j\ne0\) by the same bounds and \(g_j\ge g_0/2\).

Let \(h_0\) have simplex inner products zero at \(i\) and \(-\mathrm{sign}(z_j)g_0\) elsewhere. The frame reconstruction then gives
\[
 \|x-(m_0+h_0)\|,\ \|y-(m_0-h_0)\|
   \le 2a+\sqrt{2n}|c|+8n^{3/2}\eta
   \le 2\sqrt{n\eta}.
 \tag{2}
\]
For the first step add the radial and perpendicular errors of \(m\) to the \(h\)-error from the two displayed frame bounds. For the second, \((2a+\sqrt{2n}|c|)^2\le(n+4n/(n-1))\eta\le2n\eta\), by the shared energy bound. The two marks in (2) are \(-\sqrt{2/(n-1)}\sum_{j\in S}v_j\) for the two disjoint \(k\)-sets obtained by the sign split. Their union omits \(i\); both have radius \(R_0\). This gives paired marks, not just separate proximity bounds.

## Monitor with half weight and obtain a fixed gap

Let \(E\) be the endpoints of pairs in \(X\) whose squared distance is at least \(1-\zeta\) and whose squared norms lie in \([R_0^2-\eta,R_0^2+\eta]\). If \(E\) is empty there is nothing to avoid by (2). Otherwise put \(C=\{-y/\|y\|:y\in E\}\). The diameter bound and the near-unit partner of every \(x\in E\) give
\[
                       |f(x/\|x\|)-\kappa|\le11\eta .
\]
Indeed the relevant quotient is \((|x-y|^2-\|x\|^2-\|y\|^2)/(2\|x\|\|y\|)\); the denominator differs from \(2R_0^2\) by at most \(2\eta\), the numerator differs from \(1-2R_0^2\) by at most \(2\eta\) for the one-sided diameter bound and \(2\eta+\zeta\) for a witness partner. The estimates give the displayed constant (use \(2R_0^2\ge1/2\)). Normalizing the directions in (2) costs at most \(4\sqrt{n\eta}+4\eta\), since \(R_0\ge1/2\) and the radial error is at most \(2\eta\). Therefore **both** marks of every bad same-cone pair fall in the spherical band of half-width \(5\sqrt{n\eta}\) around \(\kappa\).

There are \(\binom nk\) marks, each uniform in direction under Haar rotation. Assign each mark weight \(1/2\), as in fractional footprint monitoring. Any bad pair forces total marked band weight at least 1. Thus the probability of failure is at most \(L\cdot2n^2\delta\) by (1) and Markov, with \(\delta=5\sqrt{n\eta}\). For \(\varepsilon=\zeta=\xi\), we have \(\eta=\alpha^2/(100n^5L^2)\), hence \(\delta=\alpha/(2n^2L)\le1/(100n^2)\), and all stability constraints hold. The failure probability is at most \(\alpha\), as claimed.
