# No distinct degree-d scalar high-moment board for d≥5

The dual split-pencil identity, together with a projective point at infinity and a small Cayley–Bacharach support theorem, closes the remaining scalar case. Combined with collinear rigidity, there exist **no** d×d arrays of d² pairwise distinct real affine-linear coefficient vectors with all row/column power moments through d−2 equal when d≥5.

## Input from the literature

Alain Couvreur, [The dual minimum distance of arbitrary-dimensional algebraic-geometric codes](https://arxiv.org/abs/0905.2345), Proposition 8.2: over an algebraically closed field, a finite projective set of at most 3m−1 points whose degree-m evaluations are linearly dependent has either m+2 collinear points or 2m+2 points on a plane conic. We use only this incidence consequence in P² over C; our actual points and moment weights are real.

## Dual support

Assume a scalar board exists and use [the dual split-pencil equivalence](nemenyi-scalar-magic-board-dual-line-pencil.md). With row points R_i=(a_i,b_i) and column points C_j=(c_j,e_j) in the dual affine plane, their signed measure annihilates every moment through m=d−1 except the pure intercept power b^m. Its difference in that power equals (−1)^d(d−1)κ, nonzero. Homogenize degree≤m polynomials to degree m in coordinates [A:B:Z]. Add the point O=[0:1:0], with weight canceling that nonzero difference. Now all homogeneous degree-m evaluations of the 2d+1 points have a nontrivial vanishing linear combination with **all weights nonzero**.

The affine dual points are pairwise distinct. There is no mixed collinear triple of affine dual points: it would correspond to concurrence of three primal lines of both shores, forcing duplicate cross-intersection X values, or parallelism across shores, which is excluded by a_i≠c_j. A line not through O therefore contains at most d points. A line through O corresponds to a fixed slope or the line at infinity; it cannot contain d affine dual points, because they would all be on one shore with equal slope. The slope polynomials differ by a nonzero constant; if one had all roots equal, the other would be a nonzero constant shift of a real d-th power and could not have d real roots counted with multiplicity for d≥3. Thus no projective line contains d+1=m+2 of the points.

Since 2d+1≤3m−1 for d≥5, Couvreur's proposition forces 2d of the points on a plane conic. The remaining point must also lie on that conic: otherwise multiply its defining quadratic by a homogeneous degree-(m−2) polynomial nonzero at the remaining point, contradicting the all-nonzero evaluation relation. Thus the entire projective dual support, including O, lies on one conic. A complex conic may be chosen real, since the homogeneous vanishing equations are real: at least one of real/imaginary coefficient parts is nonzero and still vanishes at all points.

## Eliminate every conic

A degenerate conic is impossible. If it consists of two distinct real lines, each must carry at least two affine points (no line contains d+1 projective points); any line with ≥3 affine points is monochromatic by the no-mixed-triple rule. In fact both carry at least d≥5 affine points because there are 2d affine points and each line contains ≤d. Each line is then a complete shore. O lies on at least one, forcing all slopes of that shore equal, already ruled out. A double line or complex-conjugate pair of lines is also impossible for this many distinct real points.

The smooth real conic contains O, so its affine equation has no B² term:
u a²+v ab+w a+t b+s=0.
Consequently b is determined by a, except if v a+t=0. If both the coefficient and numerator vanish at a finite a, the conic contains an entire vertical line, contradicting smoothness; hence every affine dual point has v a+t≠0.

* If v=0, the conic is the graph b=αa²+βa+γ with α≠0 (smoothness). A row-column crossing is x_ij=−α(a_i+c_j)−β. Equal row sums force all a_i equal, impossible.
* If v≠0, polynomial division gives b=αa+β+γ/(a−h), γ≠0 (again smoothness). Every shared factor is x_ij=−α+γ/[(a_i−h)(c_j−h)]. The variance in row i is γ²/(a_i−h)² times the variance of the list 1/(c_j−h), which is strictly positive since column slopes are distinct (the graph determines the intercept). Equality of first and second moments forces all |a_i−h| equal. There are at most two possibilities for the row slope, contradiction.

Therefore the scalar board cannot exist. The [earlier collinearity theorem](nemenyi-high-moment-board-collinear-rigidity.md) reduces arbitrary distinct affine-linear labels to this scalar case. Conversely degree four admits the [orthogonal bimagic board](nemenyi-quartic-rough-trade-bimagic-orthogonal-dictionary.md), so the degree-four to five obstruction is exact.

This excludes the complete d×d carrier construction requiring identical first d−2 vertex moments and d² distinct factors, not arbitrary d-regular sparse carriers, matching fewer moments, nonlinear prime charts, or actual Andrica failures. It is not a resolution of Andrica.

Archive: [quartic Cayley–Bacharach carrier elimination](https://github.com/eliottcassidy2000/math/commit/33a1d4020d45034a3f18454b93fdc1e4592d1b14), [Prouhet fifth-root prime-power clock](https://github.com/eliottcassidy2000/math/commit/5467df757f9806e6dea34f9c9f7470769a31eeab), [five-chain Sylvester Bott transition](https://github.com/eliottcassidy2000/math/commit/dfbaf36f0b1e1432eb29c05ff59d51fc8154bd14). A new point at infinity converts the lone moment defect to a total incidence relation; the conic chart then collapses to additive or reciprocal-product form.
