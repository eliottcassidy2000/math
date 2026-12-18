# Every 23-sheet cyclic remainder has a seven-orbit parity cover

The [named seven-orbit cover](./tournament-31-steiner-residual-seven-orbit-parity.md) is universal at the cyclic packing optimum: **every** 23-sheet cyclic packing on the 31-label translation chart leaves a complement in which seven full orbits suffice, and five do not. The [2232 signature multisets](./tournament-31-cyclic-steiner-maxima-census-and-power-pins.md) split as follows:

| Shortest parity cover | Minimum progression orbits among shortest covers | Number of maximal signature multisets |
|---:|---:|---:|
| 7 | 0 | 910 |
| 7 | 1 | 1292 |
| 7 | 2 | 30 |

Requiring all orbits used in the repair to have three distinct distances, the shortest parity covers instead have sizes 7,9,11,13,15 for respectively **910,285,330,405,302** maximal signature multisets. These are signature counts, independent of which orientation copy of a legal signature remains. For labeled physical banks the counts in the first table are `27762349830932875182080`, `29058233602110971183104`, `115292150460684697600` respectively, obtained by the orientation factor in the prior packing census.

## Why this test is sufficient and exact

Every cyclic triangle orbit with repeated distance is the orbit of an arithmetic progression {0,d,2d}, with d defined up to sign (31 has no equilateral case). Its parity on distance labels is the singleton at the undirected class of 2d. There are exactly 15 progression orbits, all unused by any Steiner sheet, giving the fifteen independent parity singleton repairs.

A maximum bank also leaves 15 legal orbits, since 130−23·5=15. Replace their multiplicities by support: for a shortest parity cover one never selects two orbits with the same signature because they cancel. A subset B of the distinct legal signatures can then be completed in exactly one way using the singleton progression masks at the missing bits. Its number of orbits is

    |B| + 15 − weight(XOR of the signatures in B).

Among ties minimize the second summand to get the first table. To compute the second table keep only subsets with weight 15. This subset search is exhaustive and at most 2^15 choices per signature multiset. The [standalone GNU C++17 replay](tournament-31-all-maximal-cyclic-packing-parity-remainders-replay.cpp) reuses the integer packing recursion. At each terminal branch it stores the signatures used twice, so any signature not used twice remains an available legal bitmask. It enumerates subsets by Gray order and prints both histograms and the orientation-weight exponents. The physical counts add up to the independently counted total of maximal banks.

Seven is also a necessary lower bound: each full orbit uses three pairs per translation, so the orbit count is odd and at least five when every distance must appear positively and oddly. Five would force every distance exactly once, giving a 24th cyclic Steiner sheet, excluded by the exact packing maximum. The admissible-only search can never be empty: taking *all* fifteen residual legal orbits uses each distance three times (before removing 23 sheets each distance occurs 26 times among the legal orbits). The point of the census is the exact smaller parity price and when the progression bits are needed.

This shows that the obstruction to exact-one coverage is universal while the arithmetic mechanism that repairs it is not: 30 signature layouts need two repeated-distance orbits at the shortest length, while 910 need none. The theorem concerns whole translation orbits, not noncyclic Steiner sheets or distance-five observation banks.
