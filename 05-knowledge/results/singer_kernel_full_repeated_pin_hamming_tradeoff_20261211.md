# Exact adversarial-noise budgets for all 273 Singer pins

Continue [Euler's distinct-pin distance theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797025712570459) and [the repeated integral Singer kernel](binary_cubic_singer_adjacency_unique_singular_palette_20261211.md). Now allow several actual pins with the same residue modulo 21. Let \(k_*(d)\) be the minimum number of pins giving Hamming distance at least \(d\) for recovery of the integer kernel. The full table, for all available pins, is
\[
\begin{array}{c|c}
d&k_*(d)\\\hline
1&12\\
4b+1,\quad 1\le b\le12&21b+11\\
4b+2,\quad 0\le b\le12&21b+13\\
4b+3,\quad 0\le b\le12&21b+20\\
4b+4,\quad 0\le b\le12&21b+21 .
\end{array}
\]
Distances greater than 52 are impossible. In particular 32 pins already give distance five, even though the best eleven-pin residue design by itself is not injective. The first full pass makes its previously unpinned six-cycle safe without changing the optimal number of added pins.

## Reduce to weighted cycles

Give cell \(ij\) weight \(n_{ij}\in\{0,\ldots,13\}\), its number of chosen copies. The minimum Hamming distance equals the minimum weight of a simple cycle in \(K_{3,7}\). Every nonzero zero-margin tile has a cycle in its support; a signed unit cycle is an admissible tile with exactly that support. The only simple cycle lengths are four and six. In particular the maximum distance is at most \(4\cdot13=52\), and full observation achieves it.

For a fixed pair of rows, let the seven column pair sums be \(w_j=n_{rj}+n_{sj}\). Every rectangle has weight \(\ge d\) exactly when the sum of the two smallest \(w_j\) is at least \(d\), for each row pair. Put \(h=\lceil d/2\rceil\). For each row pair, either all seven sums are at least \(h\), or one exceptional column has sum \(h-\delta\) with \(\delta\ge1\). In the latter case all other six sums are at least \(h+\delta\) for even \(d\) and \(h+\delta-1\) for odd \(d\). These are lower bounds on the sum in each column, not just a global average.

For even \(d\), a row-pair exception increases the aggregate pair sum bound \(7h\) by \(5\delta\). For odd \(d\), the change is \(5\delta-6\), i.e. \(-1\) at \(\delta=1\) and at least 4 otherwise. The sum of all pair sums is twice the number of pins; columnwise the pin count is at least the ceiling of half its three pair-sum bounds.

* \(d=4b+4\): even \(d\) and even \(h\), so the aggregate bound is \(21h/2=21b+21\).
* \(d=4b+2\): \(h=2b+1\). With no exceptions the columnwise ceilings sum to \(21b+14\). One unit of total exceptional depth makes each of the seven pair-sum bounds even after adding the other two pairs, and gives the aggregate \((21h+5)/2=21b+13\). Larger exceptional depth gives a strictly larger bound.
* \(d=4b+1\): \(h=2b+1\). If any \(\delta\ge2\), the aggregate pair sums increase by at least \(4-2=2\), already above the claimed lower bound. Otherwise each exception subtracts at most one from the baseline columnwise ceiling, and at most three exceptions exist. This gives \(21b+11\).
* \(d=4b+3\): \(h=2b+2\). Again any depth at least two increases the aggregate. For unit exceptions, a column with \(j\) such exceptions lowers its baseline ceiling by \(\lfloor j/2\rfloor\). Across at most three exceptions, the total reduction is at most one. This gives \(21b+20\).

When \(d=1\) the rectangle bound gives only 11, but fewer than twelve pins cannot give full rank, as the kernel has rank 12. Equivalently ten unread edges contain a cycle.

## Matching masks and the role of six-cycles

Put \(b\) copies at every cell first. For each remainder choose a binary layer of extra pins:
* for remainder one, in three distinct columns pin just one cell in a different row each, and in the other four columns pin any two cells. Exactly three distinct row pairs have a zero column sum, one each, so the extra rectangles have minimum one. Six-cycles already have base weight \(6b\ge4b+1\) for \(b\ge1\);
* for remainder two, omit two cells in a single column in two rows, and omit one cell of the third row in each of the remaining six columns. The omitted graph is a union of stars, so every cycle contains at least two pins;
* for remainder three, omit one cell; for remainder four, add a full layer.

For distance one use a twelve-coordinate spanning-tree repair. All constructions meet the 13-copy constraint. For any budget from 12 through 273, invert the displayed thresholds to get the optimal distance, and the corresponding arbitrary-error correction guarantee is half that distance minus a half, rounded down.
