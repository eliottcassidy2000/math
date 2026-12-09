# Complete rank-three two-sparse distance table over every finite field

The seminar settled [distance three over small fields](slack_seminar_two_sparse_gain_probe_distance_20261209.md) and [all distances for rank at least five](slack_seminar_nonbinary_two_sparse_probe_budget_all_distances_20261209.md). For **three** hidden coordinates there is a different exact answer at every distance \(D\ge2\). Let \(n_{\min}(q,D)\) be the minimum number of two-sparse readings over a field of size \(q\). Then:
\[
\begin{array}{c|l}
q & n_{\min}(q,D)\\\hline
2 & 2D\\
3 & \max(D+2,\lceil 5D/3\rceil),\ \text{except }D=3\text{ needs }6\\
4 & \max(D+2,\lceil 3D/2\rceil),\ \text{plus one if }D\ge4\text{ is even and }6\nmid D\\
\ge5 & \max(D+2,\lceil 3D/2\rceil).
\end{array}
\]
At distance one the minimum is three in every field. The ternary phenomenon is a persistent increased slope, while the quaternary phenomenon is a periodic one-row surcharge.

## Reusable checks and lower bounds

A bundle is a collection of comparisons on one edge of the triangle of variables. Singleton probes are called pins. A support of size one detects its incidence degree including pins. For size two, every edge to the third vertex detects, its pins detect, and its internal bundle detects at least its size minus the maximum multiplicity of a gain. Full support on a bundle also detects at least this last number. Combining two row systems adds their lower distance bounds. Singleton and incidence counting always give \(n\ge\max(D+2,\lceil3D/2\rceil)\).

For \(q=2\) the grounded cut law of [Shannon](https://github.com/eliottcassidy2000/math/commit/221bb4eadb5cf03b03de369e753213fa070ef0b1) is exact and gives \(2D\). Over \(q=3\), write \(u\) for the total number of pins in an \(n\)-row system. Singly supported differences give \(2n-u\ge3D\). A uniform full-support difference detects every pin and exactly half the other rows in expectation, giving \(n+u\ge2D\). Adding yields \(3n\ge5D\). The distance-three exception was proved in the earlier note.

Over \(q=4\), let \(D=2k\ge4\). If \(n=3k\), incidence saturation forces no pins and bundle multiplicity \(k\) on every triangle edge. Uniform full support detects \(2/3\) of every row in expectation, exactly \(2k\). The distance condition then forces the detection count to be constant on all full-support inputs. Writing their two ratios relative to vertex 1, the three zero-count functions depend on \(u,v,v/u\). If the sum is constant, averaging over \(v\) for fixed \(u\) forces the first function constant; the other two follow symmetrically. So each edge must use all three gains equally, requiring \(3\mid k\). This proves the one-row surcharge when \(6\nmid D\).

## Explicit constructions

In the following table, \((a,b,c)\) means the numbers of rows on the edges \(12,13,23\), each split evenly among the stated number of gains (counts differ by at most one). The final column lists pins at vertices \(1,2,3\). The three support-size checks above verify the listed distances.

| Field | Distance | Edge multiplicities | Gains per edge | Pins |
|---|---:|---|---:|---|
| 3 | 4 | \((2,2,2)\) | 2 | \((0,0,1)\) |
| 3 | 5 | \((4,2,2)\) | 2 | \((0,0,1)\) |
| 3 | 6 | \((4,2,2)\) | 2 | \((0,0,2)\) |
| 3 | 7 | \((4,4,2)\) | 2 | \((0,1,1)\) |
| 3 | 8 | \((4,4,4)\) | 2 | \((0,0,2)\) |
| 3 | 9 | \((4,4,4)\) | 2 | \((1,1,1)\) |
| 4 | 4 | \((2,2,2)\) | 2 | \((0,0,1)\) |
| 4 | 5 | \((3,3,2)\) | up to 3 | none |
| 4 | 6 | \((3,3,3)\) | 3 | none |
| 4 | 7 | \((3,3,4)\) | 3 | \((1,0,0)\) |

Distance two over a nonbinary field is attained by a triangle with nonidentity gain product and a pin; distance three over \(\mathbb F_4\) uses [Euler's five-row gain construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860216524739?thread_ts=1796855245.499679). Adding the distance-six block (10 rows at \(q=3\), 9 at \(q=4\)) to the displayed base cases covers every later distance with exactly the asserted cost: the formulas advance by those constants on adding six to \(D\).

For \(q\ge5\), distance three uses the [five-row triangle gain design](slack_seminar_two_sparse_gain_probe_distance_20261209.md). For distance four, put two distinct gains on each pair and choose the three gain sets so no triangle is balanced. If \(q=5\), take \(\{1,-1\}\) on two edges incident to vertex 1 and its other coset on edge \(23\). If \(q>5\), take \(\{1,g\}\) on those two edges for a generator \(g\), and pick two gains outside \(\{1,g,g^{-1}\}\) on \(23\). Then proper supports have a cut of size four and full support can satisfy at most two of the six rows. The constructions for distances five and six over \(\mathbb F_4\) still work, since their support checks depend only on distinct gains within a bundle. Every even \(D\ge4\) is a sum of fours and sixes, and every odd \(D\ge7\) is three plus such an even distance. Appending those blocks attains the lower bound in each case.
