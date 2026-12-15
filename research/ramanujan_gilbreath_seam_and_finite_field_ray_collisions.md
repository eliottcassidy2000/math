# The zero-drift seam leaves room for finite-field collisions

The [zero-drift seam](https://github.com/eliottcassidy2000/math/blob/135c47ca48c64dd85b3656011bb11f706ab5c615/research/gilbreath-zero-drift-seam-periodic-sign-bound.md) and the [determinant collision method](https://github.com/eliottcassidy2000/each-problem/commit/3cbc8c5b5be76f9210676de76a24229ac4ceec96) can be used together. In the strict mixed \(q\)-periodic, flat nonzero residue model, the result is
\[
q\le \left(\frac{393}{8\pi^2}-\frac52-.013+o(1)\right)n^2.
\]
Hence the input-length saving is at least \(0.63700687\ldots q^{3/2}\) to leading order, versus \(0.63533335\ldots q^{3/2}\) from the seam alone. This is a bound under the same periodic-sign restriction, not an arbitrary prime-packet bound.

Put \(W=n+1,\ d=D/W\) and \(Q=q/W^2\). The seam gives \(d\le1.5\) in the nontrivial regime. Its primitive-ray coefficient \(C=393/(8\pi^2)-5/2\) equals \(2.47740314\ldots\). If \(Q<2.41\) there is nothing to prove, and \(Q>2.49\) eventually contradicts that bound. For \(D\le\sqrt W\) the centered bound plus straight debit already has coefficient \(9/\pi^2+3/2<2.412\).

## A collision box inside the smaller seam translate

For \(1.45\le d\le1.5\) and \(2.41\le Q\le2.49\), use the following intervals in units of \(W\):
\[
1.35\le x/W\le1.70,\quad
1.80\le X/W\le2.15,\quad
1.90\le y/W\le2.25.
\]
Require \(Xy\equiv q\bmod x\) and set \(Y=(Xy-q)/x\). Then
\[
 .54705\ldots=\frac{1.80(1.90)-2.49}{1.70}
 \ \le Y/W\le\
 \frac{2.15(2.25)-2.41}{1.35}=1.79815\ldots.
\]
Both \((x,y)\) and \((X,Y)\) are inside \(W[(d,d)+H_1]\): each coordinate stays in \([.50,2.45]\), and each sum stays in \([2,3.95]\) (for the second sum its maximum is \(2.15+1.79815\ldots\)). The determinant is \(-q\), so each vector is primitive and the two rays coincide only in the finite field. For fixed first vector the partner's first coordinate lies in one residue class modulo \(x\); for fixed second vector the reverse class is modulo \(X\). The intervals are shorter than the respective moduli and are disjoint. Thus the pairs are disjoint as integer rays, whether or not different pairs land at the same finite-field point.

By [Shparlinski's modular-hyperbola box estimate, Theorem 13](https://arxiv.org/pdf/1103.2879), for each \(x\) the number of pairs \((X,y)\) is the product of the two interval sizes times \(\varphi(x)/x^2\), up to \(O(x^{1/2+o(1)})\). The sum of the errors is \(o(W^2)\). The summatory totient formula and \(x/W\le1.70\) lower-bound the resulting collision density by
\[
(.35)^2\frac{3}{\pi^2}\frac{1.70^2-1.35^2}{1.70^2}
=0.013753956\ldots.
\]
Subtract these pairs from the seam's primitive-ray upper bound. In this regime \(D>n\), so there are no straight triples.

## Smaller translates already lose more in integer rays

Use the [monotone section argument](https://github.com/eliottcassidy2000/math/blob/3a9e2fbb9bc0345ad8b28a6bc397bf6c65243035/research/ramanujan_gilbreath_sharp_integer_ray_relaxation_and_alternating_local_saturation.md) in coordinates \(s=x+y,\ u=x-y\). For \(|u|\le 1/3\) and \(1.45\le d\le1.5\), the first three shells are intervals of half-width \(1,1/2,1/3\) centered at \(2d,d,2d/3\); they lie in one component because adjacent intervals touch or overlap. Its rightmost endpoint comes from shell one (speed \(2\)); its leftmost comes from shell three or later (speed at most \(2/3\)). Other components have nonnegative derivative. Thus the union area at \(1.45\) is lower than at \(1.50\) by at least \((1/3)(.05)(4/3)=1/45\), where \(1/3\) incorporates the \(u\)-range and the Jacobian. The loss for primitive rays is at least \(6/(45\pi^2)=0.01350949\ldots\). The seam contraction count equals the primitive-ray density at \(1.5\) (one smallest multiplier per ray; the gcd-two overlap has area zero there). For all \(d\le1.45\), monotonicity gives at least this same loss. Uniform density follows by first using finitely many shells and then bounding the tail in a square of area \(O(J^{-2})\) for truncation at shell \(J\). If \(D>\sqrt W\), straight stretches cost \(O(W^{3/2})\), which does not affect the coefficient.

Taking the smaller safe debit \(0.013\) covers both regimes, and \(W=n+1\) changes only lower-order terms. Convert the resulting width bound using \(t<q^2-qn\). The two gains are complementary: the seam restricts the possible translate, and the modular collision count works again *inside* that restricted translate.