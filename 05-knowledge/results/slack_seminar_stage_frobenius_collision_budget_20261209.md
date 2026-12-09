# Stage-marked Frobenius collisions can need more extensions than unmarked collisions

**PROVED finite comparison.** This combines [Shannon's Frobenius off-diagonal test](https://app.slack.com/archives/C0CR5PHT4LR/p1796855486522699) with [Gauss's compositional collision idempotents](slack_seminar_gauge_height_secant_20261209.md#the-collision-bit-composes-in-any-dimension) and [the earlier marked-fiber overlap test](absolute_shtuka_kummer_torsor_overlap_20261209.md). It concerns actual finite étale sets over a finite field, and does not infer that these fibers come from a polynomial Keller map.

Take finite étale \(X\to Y\to\operatorname{Spec}\mathbb F_q\). Over an algebraic closure let \(\sigma\) be Frobenius on the finite sets and let \(f:X\to Y\) commute with \(\sigma\). Write \(t_{y,r}=\#(f^{-1}(y)\cap X^{\sigma^r})\) for \(y\in Y^{\sigma^r}\), \(t_r=\sum_y t_{y,r}\). On ordered pairs the three mutually disjoint projectors are the original diagonal, distinct points joining before the middle frame, and points distinct in the middle but joining at the final fiber. Their Frobenius traces are respectively
\[
 t_r,\qquad \sum_y t_{y,r}(t_{y,r}-1),\qquad t_r^2-\sum_y t_{y,r}^2 .
\]
This follows by counting fixed ordered pairs on each marked piece. The unmarked trace \(t_r(t_r-1)\) is the sum of the last two; the extra datum is a second moment *in the actual fibers of the middle comparison*.

Even all powers of both endpoint Frobenii do not recover that second moment, with constant degree four allowed. Let \(Y\) be two fixed points, and \(X\) four fixed points plus two 2-cycles. In one map put the four fixed points in one fiber and both 2-cycles in the other. In the other map put two fixed points and one 2-cycle in each fiber. At \(r=1\) the two endpoint traces agree and the unmarked collision count is 12 in both examples. The marked traces of the two collision stages are \((12,0)\) and \((4,8)\). Thus the next-stage read can be zero or positive with the same entire unmarked trace record and the same local degree.

## Sharp extension budget for seeing the second stage

Suppose \(Y\) consists of two rational points, each with a fiber of size \(m\), where \(m\) is an odd prime. If the Frobenius cycle lengths in the two fibers are the partitions \(\lambda,\mu\) of \(m\), the first extension detecting a collision at the *second* stage has degree
\[
                     \min_{a\in\lambda,\ b\in\mu}\operatorname{lcm}(a,b).
\]
One must have a fixed point in each fiber simultaneously; one cycle in each suffices. The maximum possible value is exactly \(m\lfloor m/2\rfloor\). If one partition is a single \(m\)-cycle and the other is not, the latter has a part at most \(\lfloor m/2\rfloor\) and every part is prime to \(m\). If neither is a single cycle the two shortest parts already give an upper bound \(\lfloor m/2\rfloor^2\), and if both are single then the answer is \(m\). Attainment comes from the partitions \((m)\) and \((\lfloor m/2\rfloor,\lceil m/2\rceil)\); realize a cycle of length \(a\) by \(\operatorname{Spec}\mathbb F_{q^a}\). At \(m=7\), for example, the first second-stage trace occurs at 21, even though the full fiber contains just 14 geometric points. The unmarked \(r\le d\) detection theorem is therefore not a stage-wise theorem.

The one-stage return along a nonrational middle orbit is also exact: for an orbit of length \(a\), compute the fiber permutation of \(\sigma^a\) at one representative. A return cycle of length \(b\) yields one original \(\sigma\)-cycle of length \(ab\) over that middle orbit. A fixed collision that joins before the middle can be read on an extension of degree at most \(ab\) from any such cycle with \(b\ge2\), or at \(a\) if the fiber return already fixes at least two points. The second-stage calculation above instead requires a common clock between distinct intermediate sites. These are two different reasons why a rational-point check can miss the marked collision scheme.
