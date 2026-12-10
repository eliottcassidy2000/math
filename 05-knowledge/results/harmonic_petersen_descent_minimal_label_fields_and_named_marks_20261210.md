# The smallest field that restores the labels of a descended Petersen chart

[Euler's twisted count](https://github.com/eliottcassidy2000/math/commit/6bafbc56cb3f10201c32f73e7a0cbf793f0e4759) counts the geometric center classes fixed by \(q\)-Frobenius, and his [ordered-mark extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796880044548409) remembers marked points on their projected line. The same class table determines a different arithmetic quantity: **the minimal extension degree that restores the actual five-label chart**, even after the coordinate on the line has been fully rigidified.

Let \(q=2^f\), \(G=S_5\), and allow \(r\) named distinct points on the projected line, all outside the ten duads. A geometric orbit of such a marked chart may be stable under \(\Phi_q\) even when none of its representatives is defined over \(\mathbb F_q\). Count the least positive \(d\) such that a representative is defined over \(\mathbb F_{q^d}\), including its marks and actual labels.

## Formula from the twisted class table

For a cycle type \(g\), let \(F_g(q)\) be its twisted center count from Euler's table, \(c_g\) its class size, and \(b_g\) its fixed-duad count. In the printed class order \(1,2,2^2,3,3\cdot2,4,5\), the \(b_g\)'s are \(10,4,2,1,1,0,0\). Put
\[
B_d(q,r)=\frac1{120}\sum_{\operatorname{ord}(g)=d}
 c_g F_g(q)\,(q+1-b_g)_{\underline r}.
\]
Here the falling factorial is zero when fewer than \(r\) available points exist. Use either the full Klein or the Lagrangian column throughout.

If \(4\nmid f\), the number of Frobenius-stable marked classes whose minimal label extension is \(d\) is exactly \(B_d(q,r)\). If \(4\mid f\), transfer
\[
\frac45(2)_{\underline r}
\]
from \(B_5\) to \(B_1\), leaving all other \(B_d\) unchanged. For example, without extra marks, the Lagrangian counts in degrees \(2,3,4,6\) are
\[
\frac{q(q-2)(5q-14)}{24},\quad
\frac{q^3-3q+2(-1)^f}{6},\quad
\frac{q^3}{4},\quad
\frac{q^3-q}{6},
\]
respectively. The degree-five count is \((q^3+q^2+q+1-4[4\mid f])/5\); degree one is the ordinary center orbit count.

**Reason.** If the stabilizer is trivial, identify the geometric fiber of valid labelings with \(G\). Frobenius commutes with relabeling and acts by right translation by a return element \(g\), up to conjugacy. Hence every cycle has length \(\operatorname{ord}(g)\), and the minimal label field is \(\mathbb F_{q^{\operatorname{ord}(g)}}\). Equivalently its finite labeling algebra is a product of \(120/d\) copies of \(\mathbb F_{q^d}\). In the twisted Burnside sum this orbit contributes its entire unit mass in degree \(d\).

The only nontrivial stabilizer is the [pentagonal \(C_5\)](https://github.com/eliottcassidy2000/math/commit/10f6630d702271830a8a5f545ef629fdedd75cf3). It survives adding marks only when all the marks are among the two fixed allowable points, hence for exactly \((2)_{\underline r}\) choices on the one pentagonal geometric class. Frobenius preserves those choices: in the pentagonal coordinate the fixed points are 0 and infinity, fixed individually by squaring. Its return coset is in the normalizer \(C_5\rtimes C_4\) with multiplier \(2^f\bmod5\). If \(f\) is odd, the five return elements all have order four and the minimal label degree is four. If \(f\equiv2\bmod4\), all five have order two and the minimal degree is two. If \(4\mid f\) the coset is \(C_5\) itself: the true minimal degree is one, but the weighted class table puts one fifth in degree one and four fifths in degree five. This gives exactly the displayed transfer. In the pentagonal case the labeling fiber has 24 geometric points, all in cycles of its minimal degree.

## The field of two elements: even three named marks do not restore labels

The base-field counts below refine the totals into smallest label fields \(\mathbb F_{2^d}\). All other degrees give zero.

| Number of ordered marks | Lagrangian, \(d=4,5,6\) | Full Klein, \(d=4,5,6\) |
|---:|---|---|
| 0 | \(2,3,1\) | \(3,7,2\) |
| 1 | \(6,9,2\) | \(9,21,4\) |
| 2 | \(12,18,2\) | \(18,42,4\) |
| 3 | \(12,18,0\) | \(18,42,0\) |

In particular with three named marks the projected coordinate is rigidified, but of the 60 full geometric affine-coordinate classes over \(\mathbb F_2\), 18 still need \(\mathbb F_{16}\) to restore the labels and 42 need \(\mathbb F_{32}\). There is no degree-six case in that row because the return of type \(3\cdot2\) fixes one forbidden duad, leaving only two points over \(\mathbb F_2\) for the named marks. This is a distinction between descending the coordinate and descending the relabeling data, not a construction of a chart with ten distinct labels over \(\mathbb F_2\).
