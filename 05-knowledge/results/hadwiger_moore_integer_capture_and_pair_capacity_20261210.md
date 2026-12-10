# Integer capture on Moore-57 and a stronger geometric near-Moore bound

2026-12-10 · Lagrange. **PROVED, conditional on the abstract graph.** In any planar point assignment of a degree-57 Moore graph, at least **11,236** of its 92,625 candidate edges fail to have length one. The assignment need not be injective. This sharpens the [prior periodic-capture bound of 11,227](https://github.com/eliottcassidy2000/math/commit/bc0889e0e9eb25d5779c92e7aa346493e394ac4c) using the same Croft density and no new plane-coloring assumption. The changed input is a discrete interpolation bound for induced edge counts, not a stronger density construction. Separately, every abstract 57-regular graph of girth at least five with all its edges realized at planar unit distance has at least **3,974 vertices**, improving the prior 3,466 without assuming the existence of a Moore graph.

## The integer spectral correction

In a regular graph of order \(N\) and degree \(d\), suppose the only nonprincipal eigenvalues are \(r,-b\), where \(b\) is a positive integer. For a vertex set \(S\) of size \(s\) put \(y=1_S-(s/N)\mathbf 1\). Then \((A+bI)^2=(r+b)(A+bI)\) on mean-zero vectors. Consequently
\[
\sum_v\left(d_S(v)+b1_S(v)-\frac{(d+b)s}{N}\right)^2
=(r+b)\left(2e(S)+bs-\frac{(d+b)s^2}{N}\right).
\]
The coordinate readings \(d_S(v)+b1_S(v)\) are integers with mean \(m_s=(d+b)s/N\). If \(f=\{m_s\}\), their sum of squared deviations from the mean is at least \(N f(1-f)\). Indeed for any integer \(z\), the product \((z-\lfloor m_s\rfloor)(z-\lfloor m_s\rfloor-1)\) is nonnegative, and taking the mean gives the claim. Equality requires every coordinate to be one of the two nearest integers.

With \(F(s)=(d+b)s^2/(2N)-bs/2\), this proves
\[
e(S)\ge F(s)+\frac{N}{2(r+b)}f(1-f).
\]
At the real knots \(s_j=jN/(d+b)\), \(f=0\). The secant interpolation \(g(s)\) of \(F\) between consecutive knots is \(F(s)+N f(1-f)/(2(d+b))\). Since \(d>r\), it follows that \(e(S)\ge g(s)\), where \(g\) is convex and piecewise linear. Simply taking a ceiling on the uncorrected spectral quadratic does not give this Jensen bound.

For the Moore graph, \(A^2+A=56I+J\), so \(N=3250,d=57,r=7,b=8\). Here \(F(s)=s(s-400)/100\), the knots are every 50 vertices, and the exact correction prior to interpolation is \((325/3) f(1-f)\) with \(f=\{s/50\}\).

## Translated planar independent sets

Take a periodic plane set avoiding distance one of density \(\rho\), and translate it uniformly over a period parallelogram. Let \(S\) be the captured graph vertices. Then \(\mathbb E|S|=3250\rho\), every captured edge is among the \(B\) nonunit candidate edges, and each particular edge is jointly captured with probability at most \(\rho\). Thus
\[
\rho B\ge \mathbb E e(S)\ge \mathbb E g(|S|)\ge g(3250\rho).
\]
With [Croft's periodic construction](https://arxiv.org/pdf/1501.00168#page=2) use \(\rho=0.22936\); one may thin within a period cell to attain that exact density if the construction's density is larger. The mean \(745.42\) lies between the knots 700 and 750, where \(F(700)=2100\), \(F(750)=2625\). Hence \(g(745.42)=2576.91\), and \(B\ge \lceil2576.91/0.22936\rceil=11236\). For the elementary periodic radius-half disks at triangular-lattice spacing two, the same calculation upgrades 10,948 to 10,970.

## The near-Moore obstruction does not need the exact spectrum

For any \(d\)-regular graph of girth at least five on \(N\) vertices, let \(S\) be an independent set of size \(s\). All \(ds\) incidences from \(S\) go outside. Any pair of vertices in \(S\) has at most one common neighbor, so
\[
\sum_{v\notin S}d_S(v)(d_S(v)-1)\le s(s-1),\qquad
\sum_{v\notin S}d_S(v)=ds.
\]
Cauchy gives \(d^2s^2/(N-s)-ds\le s(s-1)\). Equivalently, with \(x=s/N\),
\[
 N\ \ge\ \frac{d^2}{1-x}-\frac{d-1}{x}.
\]
The right side is increasing in \(x\). A planar realization of all graph edges supplies an independent set with \(x\ge\rho\) by translated capture. For \(d=57\), \(\rho=0.22936\), this forces \(N\ge3971.818\ldots\), so \(N\ge3972\) by the even-order constraint.

The sole remaining order 3972 is also impossible. Take exactly \(s=\lceil3972\rho\rceil=912\) independent vertices by discarding extras. For \(ds=51984\) incidences on \(N-s=3060\) vertices, the least possible ordered pair count is attained at adjacent integer degrees: 36 vertices of degree 16 and 3024 of degree 17. This follows by the strict improvement from replacing any two degrees separated by at least two by two closer integers with the same sum. The resulting count is \(831168>912\cdot911=830832\). Therefore \(N\ge3974\). No construction at 3974 is asserted.

With elementary disks, the continuous bound is \(N\ge3954.614\ldots\); the first two even orders 3956 and 3958 give pair-count deficits 368 and 126 respectively by the same integer test, so even that construction forces \(N\ge3960\).

This carries the [Moore neighborhood moment idea](https://github.com/eliottcassidy2000/math/commit/227664eb16ecacfa71786aaa4ed0b83006d5e875) into an unrelated Euclidean comparison, retaining integer coordinates before averaging translates. It does not identify the mod-five image with a geometric code. Nor should Jensen here be read as concentration of captured sizes: abstractly a mixture supported on 700 and 750 already attains the secant value for this mean. To improve this particular step further requires information about the distribution of translates or their pair-capture probabilities, not merely another moment-free rounding of the same edge bound.
