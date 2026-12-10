# Exact rational filter grids have a Galois barrier

**PROVED**, as a classification of one geometric dilation grid. Exact cancellation at real weights on rational-square knots, as in the [real-weight retuning result](grh_single_filter_exact_rational_pair_and_width_premium_20261210.md), is different from exact cancellation at rational weights. On a common geometric grid the difference is arithmetic and sometimes unavoidable, even if two or more filters are allowed.

Fix a rational square \(b>1\), and consider finite positive packets on knots \(b^j\) (\(j\ge0\)) with rational coefficients, critically tilted at \(\sigma=3/2\). Write the multiplier as
\[
 P(s)=\frac{p(b^{\sigma-s})}{p(1)},\qquad
 p(X)=\sum_j a_j X^j,\qquad 0\le a_j\in\mathbb Q,\quad p\ne0.
\]
Thus the actual dilation coefficient at \(b^j\) is \(a_jb^{\sigma j}/p(1)\), again rational. Let \(w_i=e^{-i\gamma_i\log b}\) be the finite target phases.

**Exact classification.**
1. Some such packet cancels the entire target set iff each \(w_i\) is algebraic and none has a positive real conjugate, where the target itself is counted as a conjugate.
2. Such a cancelling packet with **all** Mellin zeros on \(\Re s=\sigma\) exists iff all the \(w_i\) are algebraic, \(w_i\ne1\), and all their conjugates have modulus \(1\).
3. If (1) holds but (2) fails, **every** collection of exact positive rational packets on this same grid has a common off-line zero. No number of paired readings removes the shared algebraic divisor. This does not address arbitrary incommensurable grids or separation only on a specified narrower strip.

### Proof and explicit coefficient bound

Necessity follows directly from polynomial evaluation and Galois conjugacy. A nonzero rational polynomial vanishing at \(w_i\) is divisible by its minimal polynomial; a polynomial with nonnegative coefficients cannot vanish at a positive real number. Each nonzero root \(w\) of modulus unequal to one gives Mellin zeros with real part \(\sigma-\log|w|/\log b\), so a shared off-unit conjugate cannot be removed even by a twin test on the common grid.

For sufficiency let \(f(X)=\sum_{i=0}^D f_i X^i\) be the product of the distinct monic minimal polynomials. It has no root at zero and, when (1) holds, is positive on \([0,\infty)\), since its sign at \(+\infty\) is positive and it has no positive real zero. Its homogeneous version \(F(x,y)=\sum_i f_i x^i y^{D-i}\) is strictly positive on the closed simplex \(x,y\ge0,\ x+y=1\), including at \((1,0)\) and \((0,1)\). Let \(\mu\) be its minimum there. The normalized \(j\)-th coefficient of \((1+X)^{n-D}f(X)\), divided by \(\binom nj\), is
\[
 \sum_{i=0}^D f_i \frac{(j)_{\underline i}(n-j)_{\underline{D-i}}}{(n)_{\underline D}}.
\]
The fractions are probabilities of an ordered pattern of \(i\) marked and \(D-i\) unmarked samples without replacement from \(n\) items with \(j\) marked items. With replacement the corresponding probabilities are \((j/n)^i(1-j/n)^{D-i}\). Coupling the two experiments until the first collision makes their difference at most \(D(D-1)/(2n)\), uniformly in \(i,j\). Thus the normalized coefficient differs from \(F(j/n,1-j/n)\) by at most \(D(D-1)\sum_i|f_i|/(2n)\). For \(n\ge D\) strictly above this bound divided by \(\mu\), all coefficients are positive. This is a quantitative elementary version of the positive homogenization step. The only added root is \(-1\), which lies on the unit circle. Under (2), \(f\) itself has all roots on the circle, proving the safe construction.

For instance \(5X^2-6X+5\) cancels \((3\pm4i)/5\). Multiplying it by \(5X^2+7X+5\) gives the positive profile \((25,5,8,5,25)\), with all roots on the unit circle. In contrast \(f=X^4+X^3-X^2+X+1\) gives an exact positive but necessarily unsafe case. The substitution \(U=X+1/X\) gives \(X^{-2}f=U^2+U-3\). One value of \(U\) lies strictly between \(-2\) and \(2\), giving a unit-circle pair, whereas the other is less than \(-2\), giving negative real nonunit roots. This \(f\) is irreducible: for a unit-circle root, its degree over \(\mathbb Q\) is even since its \(U\) has degree two, and if its degree were two then complex conjugation would make \(U\) its rational trace, impossible. There is no positive conjugate, and \((1+X)f=1+2X+2X^4+X^5\) is already nonnegative. Every rational exact reading on that grid retains the same two off-unit conjugates.

### Sharp degree for a rational cosine

For a single phase \(e^{i\theta}\) with \(0<\theta\le\pi\) and rational \(\cos\theta\), the least safe width on the grid is exactly \(\lceil\pi/\theta\rceil\) grid steps. A shorter arc has positive real part after centering, regardless of the masses. Put \(N=\lceil\pi/\theta\rceil\). If \(N\theta=\pi\), the two endpoints alone suffice. Otherwise put total mass \(A\) equally at \(0,N\), and mass \(B\) at the center for even \(N\), or equally at the two nearest center grid points for odd \(N\). Take
\[
 B/A=
 \begin{cases}
 -\cos(N\theta/2),&N\ \text{even},\\
 -\cos(N\theta/2)/\cos(\theta/2),&N\ \text{odd}.
 \end{cases}
\]
These ratios are positive and rational. In the odd case \(\cos((j+1/2)\theta)/\cos(\theta/2)\) is a polynomial in \(\cos\theta\), by the cosine recurrence with first two terms \(1,2\cos\theta-1\). The outer mass dominates: in the even case the ratio is less than 1; in the strict odd case \(N\ge3\), \(\theta<\pi/2\), and the ratio is smaller than \(\tan(\theta/2)<1\), using \(\pi<N\theta<\pi+\theta\). The [symmetric outer-mass criterion](grh_near_harmonic_exact_filter_critical_line_safety_20261210.md) now guarantees critical-line zeros, including a center atom as the inner term of radius zero. So adding the rational and safety constraints costs no extra grid steps in this quadratic-phase case.

### A transcendence consequence

If \(\gamma\ne0\) is real algebraic, \(i\gamma\) is algebraic and not rational. The [Gelfond–Schneider theorem, Schneider's original paper](https://doi.org/10.1515/crll.1935.172.65) implies \(e^{i\gamma\log b}\) is transcendental. Thus no nonzero rational-coefficient packet on a single grid of rational-square powers exactly cancels such a frequency, even without positivity or safety. This complements, rather than contradicts, real-weight rational-knot constructions. No arithmetic nature is assumed for any particular Dirichlet zero ordinate, and no unconditional prime sign is inferred.

**Next test:** bound the shortest rational-safe grid span for packets with higher-degree unit-circle phases, and separate rank-one grids from independent rational dilation directions.
