# Exact noisy fixed carry budgets for the two Latin charts

2026-12-16. Start with the [named full and punctured six-star Latin charts](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md). The outside contribution is supplied; the chart and bundles are named, but the independent directions are unknown. Allow repeats as separate reports, and require a fixed bank to correct e wrong binary reports and s erasures. Put d=2e+s+1. For every d>=2 the sharp numbers of carry reports are
```
punctured, 3 independent directions:   3d + (d mod 2)
full,      6 independent directions:   6d
```
In particular one arbitrary wrong answer costs 10 versus 18. These concern errors in the carry reports, not physical adjacency edits or noisy integer counts.

## Punctured chart: weighted cube edges

Here all four literal tests for any two of the three independent bits are available. A carry test is the indicator of one edge of the three-cube of states: fix the two literals, leave the other bit free. Treat the chosen edges as an integer-weighted multiset. The distance between two states is their weighted degree sum, less twice their common edge's weight if adjacent. Over the twelve adjacent pairs the distance sum is four times the number of reports, giving the lower bound 3d.

For the parity correction to the bound, let m_x,m_y,m_z be total weights of edges parallel to each axis. For the four x-adjacent pairs, distances have form B_z+C_y, where B_z sums y-edge weights in the slice of fixed z and C_y sums z-edge weights in the slice of fixed y. The minimum is therefore at most floor(m_y/2)+floor(m_z/2). Apply this inequality in each direction: twice the sum of the three floors must be at least 3d. For odd d this forces at least 3d+1 reports.

For even d, take the six tests that fix a pair to 00 or 11, repeated d/2 times. The six tests alone have distance two: the two constant states have degree three and the six mixed states have degree one and are not joined by a selected edge. For odd d=2f+1>=3, put half-total weights f,f+1,f+1 on the direction tables (actual totals twice these). In each two-by-two table place ceil(half-total/2) on both diagonal entries and floor(half-total/2) on both off-diagonal entries. Every slice total equals its half-total; adjacent distances are exactly the sums of the other two direction half-totals, so their minimum is d. Nonadjacent distances are degree sums, bounded below by twice [floor(f/2)+2 floor((f+1)/2)] >= d for f>=1. These attain the lower bounds. The separate error-free fixed budget is [five](https://github.com/eliottcassidy2000/math/blob/e380272a12ebd72cd21079a7966201dfe57ea93b/research/moore57-six-star-latin-carry-read-optimum.md).

## Full chart: two triangles joined by a matching

Every pair of variables from distinct bundles has all four literal tests, since each inter-bundle packet pair lies in a named triple. In the six-cube of states a test depends on two coordinates; it changes across 32 of its 192 cube edges. Thus average distance on adjacent states is the number of reports divided by six, a lower bound of 6d.

Split the six variables into two triples, each containing one variable per bundle. Put the six distance-two tests above on each triple and repeat floor(d/2) times. If d is even this is enough. If d is odd, join the triples by a cyclic matching that never pairs variables of the same bundle. On each of the three matching edges add the 00 and 11 tests. If just one triple changes, each flipped variable yields one changed matching test, in addition to distance d-1 from its triple bank. If both triples change, their own distance is already at least 2(d-1)>=d. This attains 6d. The separate error-free fixed budget is [nine](https://github.com/eliottcassidy2000/math/blob/d29971b88a1e4da82d37370db9714c100800657e/research/moore57-six-star-first-parity-only-trade-six-by-twelve.md).

Exact codeword distances were independently enumerated at every d=2 through 13 (eight states and 64 states respectively). The formulas and constructions apply to all larger fault budgets with repeatable reports. The adjacent-pair count is the key distinction from the [typed double-C8 fault tariff](https://github.com/eliottcassidy2000/math/blob/330124685f164dfd991c77306108fbe04b08b841/research/moore57-double-c8-noisy-typed-contact-exact-tariff.md): a carry is a two-literal conjunction, not a typed single-coordinate report.
