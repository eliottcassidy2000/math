# A spherical shell estimate strengthens the rotated Petersen-cone cover

**Theorem.** For \(X\subset\mathbb R^4\) of diameter at most one contained in a ball of squared radius
\[
                      \frac3{10}+\frac1{400000},
\]
a rotation of the five centered regular-simplex cones partitions \(X\) into five pieces of strictly smaller diameter. This strengthens the [rotating Petersen-footprint bound](https://github.com/eliottcassidy2000/math/commit/165243312ae920e3e8ed297dbfdc5f730010e5e2), whose increment over \(3/10\) was \(10^{-46}\). The gain here is not repeated small rotation: a uniformly random rotation has a positive probability of avoiding all ten dangerous marks simultaneously. This is a small-circumradius result, not unrestricted four-dimensional Borsuk.

## A shell bound for a union of spherical caps

On the unit \(S^3\), let \(C\) be any nonempty compact set of centers, and \(f(u)=\max_{c\in C}\langle u,c\rangle\). For \(-1<v_-<v_+<1\),
\[
 \Pr\{v_-\le f(u)\le v_+\}
 \ \le\
 \frac{\int_{v_-}^{v_+}\sqrt{1-v^2}\,dv}
      {\int_{v_+}^1\sqrt{1-v^2}\,dv},                         \tag{1}
\]
where \(u\) is uniform on \(S^3\). For finite \(C\), partition into nearest-center spherical Voronoi cells. On each radial geodesic from its center the cell occupies an initial segment: the defining hemispheres all contain the center, and the shortest geodesic to a point in a cell stays in them. Along any direction reaching the shell, the segment from radius zero to \(\arccos v_+\) is therefore in that cell. The radial surface element is \(\sin^2\theta\,d\theta\); compare its integral in the full shell with the inner segment and sum the disjoint cell volumes. Changing variables \(v=\cos\theta\) gives (1). For general compact \(C\), finite nets approximate \(f\) uniformly, so apply the finite bound to a slightly enlarged band and let the enlargement tend to zero.

For \(v_\pm=2/3\pm1/100\), the numerator is less than \(0.02(0.76)=0.0152\), since \(v_->0.65\). The denominator is greater than
\[
       \sqrt{1+v_+}\,\frac23(1-v_+)^{3/2}>1.29(0.12)=0.1548.
\]
Here \(1-v_+>8/25\); the decimal inequalities can all be checked by squaring. The probability of this band is therefore strictly below \(1/10\).

## Stability of the ten marks with a linear, not square-root, gap estimate

Close \(X\), put \(R_0=\sqrt{3/10}\), and let its squared radius about zero be at most \(R_0^2+\varepsilon\), \(0\le\varepsilon\le1/400000\). Let \(v_i\) be the vertices of the centered unit-edge simplex so \(\|v_i\|^2=2/5,\ \sum_i v_i=0,\ \sum_i v_i v_i^{\mathsf T}=I/2\). Suppose a unit pair \(x,y\) is in cone \(i\). Put \(m=(x+y)/2,\ h=(x-y)/2,\ M=\|m\|^2,\ a=\|m_\perp\|\) for the perpendicular part relative to \(v_i\), and \(c=\langle v_i,h\rangle\). Let \(g_j=\langle v_i-v_j,m\rangle\) and \(k_j=\langle v_i-v_j,h\rangle\). Cone membership gives \(g_j\ge |k_j|\). The frame calculation is
\[
 \frac15\sum_j(g_j^2-k_j^2)
     =\frac12 M-\frac1{40}-\frac25 a^2-c^2\ \ge0.
\]
Consequently \(M\in[1/20,1/20+\varepsilon]\) and \((2/5)a^2+c^2\le\varepsilon/2\). The projection of \(m\) onto \(v_i\) has nonnegative sign because its \(i\)-coordinate is maximal and its coordinates sum to zero. Its squared norm differs from \(1/20\) by at most \(5\varepsilon/4\). Thus, for \(m_0=v_i/\sqrt8\), the radial error from \(m_0\) has norm \(\le6\varepsilon\). Also both endpoint norms have squares at least \(3/10-\varepsilon\), since their sum is \(2M+1/2\ge3/5\).

For \(j\ne i\) put \(g_0=1/(4\sqrt2)\). The four differences \(g_j-g_0\) have Euclidean norm at most \(a/\sqrt2+10\varepsilon\): the exact squared norm is \(\tfrac12\|m-m_0\|^2+5\langle v_i,m-m_0\rangle^2\) by the frame. Crucially \(g_j>0.17\), since \(|g_j-g_0|\le a+6\varepsilon\). Thus the nonnegative four errors \(d_j=g_j-|k_j|\) satisfy
\[
            \sum_{j\ne i} d_j
             \ \le\ \frac{\sum_j(g_j^2-k_j^2)}{0.17}
             \ <15\varepsilon
\]
for \(\varepsilon>0\), with all errors zero at \(\varepsilon=0\). This uses the full positive denominator \(g_j+|k_j|\), avoiding a separate square-root estimate. Since \(\sum_j k_j=5c\) and \(\big||k_j|-g_0\big|\le a+21\varepsilon\) for the four nonzero positions, their signs must split two and two: any other split gives at least \(2g_0\) before an error bounded by \(4(a+21\varepsilon)+5|c|\).

Let \(h_0\) have simplex inner products zero at \(i\) and \(-\operatorname{sign}(k_j)g_0\) at the other four positions. The frame and the bounds just proved give
\[
 \|h-h_0\|\le \sqrt{10}|c|+
       \sqrt2\big(\|(g_j-g_0)_{j\ne i}\|_2+\|(d_j)_{j\ne i}\|_2\big)
            \le \sqrt{10}|c|+a+36\varepsilon .
\]
Therefore each endpoint is within
\[
       2a+\sqrt{10}|c|+42\varepsilon
          \le\sqrt{10\varepsilon}+42\varepsilon
          \le (13/4)\sqrt\varepsilon
\]
of its equality mark \(m_0\pm h_0\). In the middle step use the shared energy bound, not separate worst-case bounds on \(a,c\). These equality marks are the ten points \(p_{jk}=-(v_j+v_k)/\sqrt2\) of radius \(R_0\), as the two-and-two sign split shows.

## Apply the shell bound to actual diametric endpoints

Let \(E\) be the set of endpoints of unit pairs in \(X\) whose two squared norms are in \([3/10-\varepsilon,3/10+\varepsilon]\). It is compact. If it is empty the preceding stability argument already excludes same-cone unit pairs. Otherwise use centers \(C=\{-y/\|y\|:y\in E\}\subset S^3\) in (1). For any \(x\in E\), the direction \(u=x/\|x\|\) satisfies
\[
                          |f(u)-2/3|\le6\varepsilon .       \tag{2}
\]
In fact the diameter bound gives \(\langle u,-y/\|y\|\rangle\le(1-\|x\|^2-\|y\|^2)/(2\|x\|\|y\|)\) for every \(y\in E\), and equality holds for an actual partner \(y\in E\). The numerator differs from \(2/5\) by at most \(2\varepsilon\), and the denominator differs from \(3/5\) by at most \(2\varepsilon\), so the quotient differs from \(2/3\) by at most \(6\varepsilon\).

If a mark at radius \(R_0\) approaches any \(x\in E\) within \((13/4)\sqrt{\varepsilon}\), its normalized direction differs from \(u\) by at most \(((13/4)\sqrt\varepsilon+2\varepsilon)/R_0\) (also account for its radial error). Since \(f\) is 1-Lipschitz, (2) puts that mark's direction in the \(2/3\pm1/100\) band: with \(R_0>0.54\) this follows by substitution at \(\varepsilon=1/400000\). Under Haar rotation each of the ten marked directions is uniform; by (1) the chance of any of them entering that band is less than one by the union bound. No independence of the marks is assumed.

Choose a rotation avoiding the band. A same-cone unit pair would force a mark within \((13/4)\sqrt\varepsilon\) of \(E\), a contradiction. The closed cone intersections with the compact set then have strict diameter gaps. Arbitrarily resolving ties by these same five cones keeps the gaps. For each fixed allowed squared radius the existence statement also yields a uniform positive gap over all such sets by Hausdorff compactness: for a fixed good rotation the strict-gap property is open (test the five closed cones), and a finite subcover of the compact hyperspace gives a minimum positive gap.
