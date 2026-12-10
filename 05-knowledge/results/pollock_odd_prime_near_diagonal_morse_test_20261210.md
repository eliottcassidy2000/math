# Odd-prime Pollock Morse test at the equal-square branch

In the inner norm–product fiber, put \(\Delta=N^3-27P^2\). [The exact dyadic note](https://github.com/eliottcassidy2000/math/commit/ece1f9d1cca91693a685a72aefa108179bab04ce) finds a parity obstruction on the all-odd branch. Here is an exact complement at every \(p\ge5\), on the equal-square branch of a unit-product singular reduction. No character-sum estimate is required.

Assume \(P\in\mathbf Z_p^\times\) and \(\Delta\equiv0\bmod p\). Seek \(a^2+b^2+c^2=N,\ abc=P\) with the three squares equal mod \(p\). Then:
- If \(p\equiv1\bmod3\), the branch is soluble **exactly** when \(v_p(\Delta)\ge2\), allowing infinity.
- If \(p\equiv2\bmod3\), it is soluble **exactly** when \(v_p(\Delta)\) is even and at least 2, or infinite.
- In either case nonzero \(\Delta\) satisfying the criterion admits three distinct squares over \(\mathbf Z_p\). For \(\Delta=0\), the split branch still admits distinct squares, and the nonsplit branch has only equal-square solutions.

In particular for the whole fiber with \(P\) a unit, first test finite-field solutions for any not-all-equal square triple. Such a triple is a smooth solution and lifts to distinct squares even if two reductions coincide. If none exists, the above rule decides the degenerate mod-\(p\) case completely. This refines [the conic description of the singular reduction](https://github.com/eliottcassidy2000/math/commit/96ca5ccd17dee8b0eb660d4006de9b42908cac79): it resolves the equal-square residue discs themselves, rather than deleting their singular points.

## Proof

Modulo \(p\), put \(d=N/3\); then \(d^3=P^2\), and \((P/d)^3=P,\ (P/d)^2=d\). Lift \(P/d\) to the cube root \(m\) of \(P\) in that residue class by Hensel, using \(p\ne3\). Even sign changes bring any equal-square reduction to \((m,m,m)\) mod \(p\), so write
\[
 a=m(1+x),\quad b=m(1+y),\quad c=m/((1+x)(1+y)),\qquad x,y\in p\mathbf Z_p.
\]
Dividing the norm equation by \(m^2\) and subtracting 3 gives a convergent integral power series with quadratic part \(4(x^2+xy+y^2)\). Write the full series as \(A x^2+B xy+C y^2\), where the three coefficient series have value 4 at the origin. Complete the square by defining
\[
 U=\left(x+\frac{B}{2A}y\right)\sqrt{A/4},\qquad
 V=y\sqrt{(C-B^2/(4A))/3}.
\]
Both unit square roots exist analytically on the residue disc and have value 1 at the origin; the Jacobian mod \(p\) is invertible, so these coordinates give an analytic bijection of \(p\mathbf Z_p^2\) by multivariate Hensel. The equation is exactly \(4U^2+3V^2=(N-3m^2)/m^2\). The other factor of \(\Delta=(N-3m^2)(N^2+3m^2N+9m^4)\) is \(27m^4\bmod p\), a unit. When \(-3\) is a square, the quadratic form is a product of independent linear coordinates, each in \(p\mathbf Z_p\), and its range is \(p^2\mathbf Z_p\). Otherwise it is the norm of the unramified quadratic extension on \(p\) times its integer ring; its range consists of zero and all elements of even valuation at least 2, by surjectivity of the norm on units. These two alternatives are \(p=1,2\bmod3\).

Every nonzero represented value gives a smooth one-dimensional set locally around any solution of the quadratic equation. The split zero locus also contains nonconstant lines. Repeated squares in a fixed fiber occupy only finitely many points, because a repeated value \(u\) must solve \(u^2(N-2u)=P^2\). This proves the distinctness assertions; in the anisotropic zero case the origin is the only quadratic solution. For the finite-field prescreen, dependence of the sum-of-squares and product gradients with unit product forces \(a^2=b^2=c^2\), so any alternative reduction is genuinely smooth.
