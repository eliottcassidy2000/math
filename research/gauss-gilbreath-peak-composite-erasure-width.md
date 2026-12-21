# Four composite checks tolerate two erasures for the Gilbreath width objective

Use the [four unindexed composite exclusions](gauss-gilbreath-peak-four-composite-checks-width61.md) from the P=2909 peak window: A=14957561, B=14957581, C=14957741, D=14957801. An erasure means a check did not report its known arithmetic fact, and the corresponding exclusion is omitted. It is not a lie.

| Retained checks | Peak width | Agreement row |
|---|---:|---:|
| ABCD | 61 | 80 |
| BCD | 65 | 80 |
| ACD | 68 | 80 |
| ABD | 83 | 80 |
| ABC | 113 | 80 |
| AB | 275 | 90 |
| AC | 219 | 101 |
| AD | 158 | 80 |
| BC | 225 | 101 |
| BD | 162 | 80 |
| CD | 230 | 88 |

So **four checks guarantee width at most 113 after any one erasure**, and **at most 275 after any two**, with agreement by rows 80 and 101, respectively. These claims keep the original indexed mod-4 word; the new observations have no ranks. They are weaker objectives than reconstructing rank 968185: [the mixed rank pinning bank](https://github.com/eliottcassidy2000/abstract-structures/blob/45a5e6d3bd3ad7e8d641f472c0ed7a7df78cfdb3/abstract-concepts/gilbreath-mixed-rank-pin-three-and-nine.md) needs nine checks to survive one erasure and cannot survive two. Finite fold coalescence is possible when that rank is still ambiguous.

A fifth check, the positive unindexed witness 14957893 or 14957897, improves the one-erasure guarantee to **83**. If the extra prime read erases, the remaining quartet gives 61. Otherwise, erasing A, B, C, D gives widths 65, 68, 83, 74 respectively in both constructions; all cases agree by row 80. A true prime forbids crossing it; a composite exclusion forbids using it as a vertex. The two operations do not need to be interchangeable to compensate for a missing observation.

## Replay

Use the earlier composite-bank replay, replacing its last benchmark selection with all four single deletions and all six retained pairs. For the mixed variant add `(z.witnesses||[]).every(x=>x<=C[j]||x>=C[y])` to its existing raw-edge test, and pass `witnesses:[14957893]` (or the other checked prime) in the graph-building call. Check the witness's primality separately. In each case trim first and use the same mode-2 structural quotient until singleton. None of the tables is an optimality claim over possible banks, a new global cutoff, or an infinite Gilbreath proof.
