# Two named Petersen seams: exact simultaneous fixed-bank budgets

On the five-label code of [marked Petersen seams](https://github.com/eliottcassidy2000/math/blob/51911223fbb7c889082de5c748d9e1ce0141fef3/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), fix a pair of distinct target seam coordinates. One supplied query bank must recover their two-bit vector under at most e wrong answers and s known erasures. Set t=2e+s+1. Exhaustive exact enumeration of all 32 codewords and all 2^15 query masks gives the following sharp table.

| t | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Two target seams share two physical comparisons | 2 | 3 | 7 | 9 | 12 | 15 |
| Two target seams share one physical comparison | 2 | 4 | 7 | 9 | 12 | 15 |

For t>6 recovery is impossible even with all queries. In particular, tolerating two wrong replies takes **12 queries** for both targets, versus **11** for one and **14** for the whole board. A shared comparison saves one query in the single-erasure regime, but not in either row of this table once t≥3. This concerns fixed nonadaptive banks, not a claim about adaptivity or arbitrary weighted prices.

## Exact certificate

For a query mask S and marked targets a,b, its target separation distance is the minimum of |S ∩ supp(c)| among binary seam-code words c with c_a or c_b nonzero. A difference below t can be hidden by splitting the differing nonerased positions into two sets of at most e and erasing at most s others. At distance at least t the two output fibers cannot meet under the fault model. Thus minimizing mask size with this rank-free, distance-only test gives both sides of the optimum. Label symmetry makes it enough to fix the first target at the first seam, because the action is transitive on seams; every second target is then enumerated, without assuming two physical intersection sizes are complete orbit data.

Generate seams in lexicographic order of their two lexicographically labeled, disjoint pairs; the first is (01|23). Generate each word as the XOR of the four cross comparisons relative to an increasing tournament, iterating the 1024 ten-edge inputs and deduplicating. For every second target j, scan every 15-bit mask S, compute the above minimum against the words with a nonzero target, and retain the least cardinality among S of distance at least t. This short independent traversal checks 14×32768 mask/target configurations. For example with second seam index 1, one optimal mask at t=5 is the integer 15103; with second seam index 4, it is also 15103. The exact replay is linked below when available.

The [one-target analytic repair](https://github.com/eliottcassidy2000/math/blob/e3a0b5356247ed02c60c88ace781ef6fc4c6247f/research/tournament-seam-optimal-local-decoding-with-errors-and-erasures.md) builds disjoint XOR blocks. Two targets need a joint separation test rather than just adding their individual credit requirements. This gives a concrete threshold between one named seam and the full Petersen code; no claim transfers to the integral threefold obstruction or to smooth 4D manifolds.
