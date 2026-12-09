# Which vector-valued phase costs admit an ordered optimum?

Extend [Shannon's signed scalar criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796857779240059), [Euler's simultaneous FIFO/majorization result](https://app.slack.com/archives/C0CR5PHT4LR/p1796857756075709), and the [marked interval tail for Smith exponents](slack_seminar_phase_fifo_smith_deadline_20261209.md). This separates all scalar readings from one genuine multi-perspective measurement.

Give each directed phase edge e a fixed vector toll \(v_e\in\mathbb R^d\), repeated periodically. The load of a token is the sum of the vectors along its lifted monotone path. We compare matchings with fixed endpoints and total edge quotas, allowing arbitrary matchings consistent with those quotas. The ordered matching is the sorted periodic lift.

**Gram criterion.** For a fixed symmetric matrix W, the ordered matching minimizes the sum over tokens of \(z^\top Wz\), universally over all charts and quotas, if and only if
\[
 v_e^\top W v_f\ge0\qquad\text{for every ordered pair of phase edges }e,f .
\]
The criterion holds in particular for positive semidefinite W, and tests the *off-diagonal* Gram entries, not just squared edge norms.

**All-perspectives criterion.** The ordered matching minimizes \(\sum\Phi(z)\) for every convex \(\Phi:\mathbb R^d\to\mathbb R\) and all charts/quotas if and only if the nonzero \(v_e\) lie on a **single nonnegative ray** (the all-zero case is trivial). Even nonnegative vector entries, and a nonnegative Euclidean Gram matrix, do not suffice for the all-perspectives statement.

## Local calculation and globalization

For two lifted starts \(a\le b\) and ends \(c\le d\), consider a legal crossing, so \(b\le c\). Let p be the vector toll from a to b, r from b to c, and q from c to d. The ordered load pair is \((r+p,r+q)\); the crossed pair is \((r+p+q,r)\). The difference **crossed minus ordered** in quadratic cost is exactly
\[
 2p^\top Wq.
\]
The common middle interval r disappears. If all elementary pairs have nonnegative W-inner product, then any two interval sums do as well. Thus every legal uncrossing decreases the cost and preserves quotas and endpoints. Periodic uncrossing terminates at the ordered shift by the same integer inversion potential as for scalar exponents. Conversely, for any chosen edge pair, realize it as two separated lifted singleton intervals, ordered using a later lap if needed. These give p and q equal to the two vectors, and both candidate matchings are legal, with identical total edge counts. A negative inner product yields a strict crossing advantage.

For the second claim, being better for *every convex function* in the two-token test is exactly that both new load points \(r+p,r+q\) lie on the segment between \(r\) and \(r+p+q\); their sums already agree. Sufficiency follows by writing each as the complementary affine interpolation of the old two. Necessity follows by taking the convex squared distance to that segment, which is zero for the crossed load pair and positive if either ordered point lies off it. Subtract r: containment says p and q are nonnegative collinear (including zero), with both zero required if \(p+q=0\). Thus every pair of nonzero elementary edge vectors must be on the same ray, by the singleton tests. This condition is also sufficient to apply every convex uncrossing.

## Two projections, same marginal optima, incompatible joint preference

Use consecutive edge tolls \(v_0=(1,0)\), \(v_1=(0,1)\). With starts 0,1 and ends 1,2 the ordered loads are \((1,0),(0,1)\); crossing gives \((1,1),(0,0)\). Checking either coordinate separately shows identical multisets and misses the tradeoff. The Euclidean squared cost also ties. But the PSD quadratic \(\Phi(z)=(z_1-z_2)^2\) makes ordered cost 2 and crossed cost 0. The all-positive scalar travel \((z_1+z_2)^2\) makes ordered cost 2 and crossed cost 4. The two readings thus demand opposite gluings, even though their weights arise from the same two physical edges and each cost is a sum of squares. This is a finite relational obstruction, not a claim about an absolute arithmetic comparison object.
