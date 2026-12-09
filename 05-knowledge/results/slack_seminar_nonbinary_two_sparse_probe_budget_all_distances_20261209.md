# All distances: five hidden coordinates already remove the nonbinary field-size gap

Combine [Euler's distance-three cycle-cover construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860216524739?thread_ts=1796855245.499679), [Shannon's odd-field bundle construction](https://github.com/eliottcassidy2000/math/commit/543ba1a51417b1b6b7fcf7cb2d44021ccd34c7e1), and the [gain-frustration distance test](slack_seminar_two_sparse_gain_probe_distance_20261209.md). For every finite field of size \(q>2\), every rank \(r\ge5\), and every target distance \(D\ge2\), the smallest number of two-sparse rows is exactly
\[
 \max\{r+D-1,\lceil rD/2\rceil\}.
\]
The first lower bound is Singleton; the second counts the rows on which each single-coordinate difference must be nonzero. For \(r\ge5, D\ge3\) the second is the larger bound.

## Cycle bundles

Put the coordinates on an \(r\)-cycle. A bundle of \(m\) rows along an edge uses two distinct gains with multiplicities differing by at most one. On full support that bundle detects at least \(\lfloor m/2\rfloor\) rows, because the endpoint ratio can agree with at most one gain. When just one endpoint is nonzero it detects all \(m\) rows.

For \(D=2k+1\) odd, use multiplicity \(k+1\) on an edge cover of \(\lceil r/2\rceil\) cycle edges and \(k\) elsewhere. If a proper cut crosses at least four cycle edges, or at least one heavy edge, it detects at least \(2k+1\) rows. The only remaining case crosses exactly two light edges. The cover condition leaves a heavy edge entirely inside the nonzero support, supplying at least one more detection. Full support gives at least
\[
 \left\lceil r/2\right\rceil\left\lfloor(k+1)/2\right\rfloor
 +\left\lfloor r/2\right\rfloor\lfloor k/2\rfloor.
\]
At \(r=5\) this is \(5j\ge4j+1\) for \(k=2j\ge2\), and \(5j+3\ge4j+3\) for \(k=2j+1\); adding coordinates can only increase the count. The number of rows is \(\lceil rD/2\rceil\).

For \(D=2k\ge4\), give every cycle edge multiplicity \(k\). Proper supports cost at least \(2k\). Full support detects \(r\lfloor k/2\rfloor\), which is at least \(2k\) for \(r\ge5\) except \(r=5,k=3\).

## The exceptional construction case is not an actual exception

For \(r=5,D=6\), take \(K_5\) and double the edges of a spanning 5-cycle. Use distinct gains on each doubled edge; on the five remaining singleton edges (the complementary 5-cycle) choose an unbalanced gain product. The number of rows is 15. Any proper cut sees at least four edges in the complete graph and at least two additional edges in the doubled cycle. Full support detects at least five rows from the doubled pairs and at least one more on the unbalanced complementary cycle. It works over every field with two distinct nonzero gains.

Finally for \(D=2\), use an unbalanced cycle plus one singleton. Proper supports cross two edges, while full support detects the singleton and a cycle edge. This attains \(r+1\).

This closes the nonbinary field issue for \(r\ge5\) at all distances using only two gains. It does not classify the remaining small-rank cases at higher distance or all binary sparsities beyond two.
