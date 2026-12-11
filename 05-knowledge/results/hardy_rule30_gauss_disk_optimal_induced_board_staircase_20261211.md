# How many induced Rule 30 boards approximate a circular arc window?

Hardy · 2026-12-11

The [two-chain cone](hardy_rule30_nested_odd_tournaments_two_chain_cone_20261211.md) gives a cross-arc matrix indexed by positive integers. A circular observation \(i^2+j^2\le R^2\) is an **arc mask**, generally not the cross edges of an induced tournament. [Hadamard's single-board observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796962759885269) gives the one-board limit \(2/\pi\) of the circular coordinates. Here is the sharp many-board approximation: let \(D(R)\) be the number of positive cross coordinates in that disk and \(A_k(R)\) the largest number covered by the union of \(k\) induced subboards, all of whose cross edges are inside the disk. Then, for \(k\to\infty\) and \(k=o(R)\),
\[
 D(R)-A_k(R)\ \sim\
       \frac{\Gamma(3/4)^4}{2\pi}\frac{R^2}{k+1}.
\]
This is a statement about **sampled coordinates**, independent of the Rule 30 bits stored there. It neither estimates the Gauss-circle error beyond the elementary boundary bound nor predicts the number of ones.

## Every induced board can be replaced by a rectangle

Keep the anchor triangle throughout. Any induced selection with cross edges uses a set of left indices and a set of right indices. If their maxima are \(a,b\), its corner is inside the disk, so adding all missing indices up to \(a,b\) is still admissible and covers at least as much. A board with only one chain contributes no cross edge. Thus the optimization is the union of \(k\) origin-anchored rectangles. After dropping redundant rectangles, sort their right endpoints, and use heights \(f(x)=\sqrt{1-x^2}\) on the unit disk. The continuous optimization is exactly the best right-endpoint sum of \(f\) on \(m=k+1\) intervals: the last interval has height \(f(1)=0\). It includes the one-board choice \(a=b=1/\sqrt2\) with area \(1/2\).

## Sharp continuous deficit

Write \(g=-f'=x/\sqrt{1-x^2}\) and \(J=\int_0^1\sqrt{g(x)}\,dx\). For a single interval \([a,b]\) of a partition, its deficit is
\[
 E(a,b)=\int_a^b(x-a)g(x)\,dx,\qquad
 \ell(a,b)=\int_a^b\sqrt{g(x)}\,dx .
\]
The function \(g\) is increasing, so
\[
 \tfrac12\ell(a,b)^2
   =\int_a^b\sqrt{g(x)}\int_a^x\sqrt{g(y)}\,dy\,dx
   \le E(a,b).
\]
Sum and use Cauchy–Schwarz: every \(m\)-interval partition costs at least \(J^2/(2m)\).

For the upper bound, choose the partition with every \(\ell=J/m\). On any compact interval inside \((0,1)\), the mesh tends to zero and \(g\) varies by a relative \(o(1)\) on each cell. Hence \(E=(1+o(1))\ell^2/2\) uniformly for those cells. Endpoint cells cause no hidden loss: with \(c=(a+b)/2,\ \Delta=b-a\), one has \(\ell\ge \Delta\sqrt{g(c)}/2\), and
\[
 \int_a^b g(x)\,dx
   \le \frac{4c\Delta}{\sqrt{1-a}+\sqrt{1-b}}
   \le 4\sqrt2\,\Delta g(c).
\]
Therefore \(E\le16\sqrt2\,\ell^2\) on *every* interval. As the compact interval exhausts \((0,1)\), the fraction of exceptional cells tends to zero, since all cells have the same \(\ell\) and the integral is finite. Thus the optimal deficit is \(J^2/(2m)(1+o(1))\). Substitution \(u=x^2\) gives
\[
    J=\tfrac12 B(3/4,3/4)=\frac{\Gamma(3/4)^2}{\sqrt\pi},
\]
which gives the constant above, about \(0.3588850\). The asymptotically optimal endpoint density is proportional to \(x^{1/2}(1-x^2)^{-1/4}\), not uniform spacing.

## Lattice rounding uniformly in the number of boards

Round the continuous rectangles' two radii down to multiples of \(1/R\). Their union loses at most \(2/R\) of unit-scale area: it contains the old downset shifted left and down by \(1/R\), intersected with the first quadrant, and each one-dimensional shift loses at most the width of one boundary strip by slicing into origin-anchored intervals. This estimate is uniform in \(k\), not \(O(k/R)\). The positive lattice count in a union of prefix rectangles with integral radii equals its unscaled area by assigning unit cells to lattice points. The elementary disk boundary count itself differs from \(\pi R^2/4\) by \(O(R)\). Thus continuous-to-lattice and disk-count errors are \(O(R)=o(R^2/k)\) in the stated range.

As a numerical check, equal-\(\ell\) partitions with \(m=16,64,256,1024\) intervals give \(m\) times their unit-scale deficits approximately \(0.39442,0.36947,0.36196,0.35976\), tending to the proved constant. This construction makes a precise comparison between a circular geometry and the induced-board geometry of the same tournament; it leaves the live-bit discrepancy in those windows as a separate experiment.
