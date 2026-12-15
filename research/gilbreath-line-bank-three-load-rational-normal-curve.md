# At most three repeats per direction attain the universal line-bound price

The [line-kernel tariff](https://github.com/eliottcassidy2000/abstract-structures/blob/bb5dc60523cdaa7e5ec069d9ac44a67e0339c844/abstract-concepts/gilbreath-line-kernel-exact-all-loss-budget.md) gives the minimum of \(t(q^2+q+1)\) reports in four phases for \(1\le t\le q\). Repeating one plane \(t\) times attains it, but may overload a single direction. The [distinct-bank tariff](https://github.com/eliottcassidy2000/math/blob/027f7a14d163a1450ed77b2a7d1bb451b683e190/research/gilbreath-four-phase-odd-field-distinct-line-tariff.md) shows what can happen if every direction is capped at one. Between them, **a cap of three always suffices at the original repeated price**, independently of the field size and the demanded number of reports.

For each of \(t\) distinct \(a\in\mathbf F_q\) buy the directions of the projective plane
\[
H_a=\{[x_0:x_1:x_2:x_3]:x_0+a x_1+a^2 x_2+a^3x_3=0\}.
\]
Every projective line meets every one of these planes, so gets at least \(t\) reports. At a given direction the membership equation is a nonzero polynomial of degree at most three in \(a\); the multiplicity is at most three. The total is exactly the lower bound. No genericity search or field-character assumption is needed. More generally with \(k\) phases use terms through \(a^{k-1}\), giving peak \(\min(t,k-1)\) for a remainder bank with \(1\le t\le q\). Uniform copies for the quotient of the tariff add the same amount at every direction.

## Explicit loads and omission of unavailable views

In four phases Vandermonde independence of at most four chosen normals means every pair of planes meets in a line, every triple meets in one point, and no four share a point. Thus the counts of directions of load exactly three, two, and one are respectively
\[
\binom t3,\qquad
\binom t2(q+1)-3\binom t3,\qquad
t(q^2+q+1)-2\binom t2(q+1)+3\binom t3.
\]
For \(q=5,t=4\): 124 reports on 92 directions, with loads one, two, three on 64, 24, 4 directions. This compares to 130 fully distinct reports; the comparison is about maximum per-direction load, not a claim that 92 is a minimum support size. A failure that erases all repeated reports for a direction is a different fault model.

Treat \(a=\infty\) as the plane \(x_3=0\), the leading coefficient of the corresponding homogeneous cubic. Each unavailable direction rules out at most three of the \(q+1\) parameters of the resulting projective parameter line. Hence \(m\) prescribed unavailable directions can all be avoided without changing the price or peak load whenever \(t+3m\le q+1\). In \(k\) phases the sufficient condition is \(t+(k-1)m\le q+1\). This is useful when an actual selector bank can name forbidden directions: they are constraints on one explicit polynomial parameter, not free sign choices. It does not yet prove the remaining directions occur as marked prime selectors.

Among constructions that superpose planes, load three is already mandatory in four phases once \(t\ge3\), since any three planes intersect. Whether a different weighted design can achieve the optimum with a global cap of two at interior tariffs is a separate question; the plane-intersection argument doesn't decide it.
