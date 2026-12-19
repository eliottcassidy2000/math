# Minimum pinned Gilbreath banks need not upgrade by inclusion

**PROVED for width seven, ordinary cap 14, and at most two gaps above 8.** Trust the two outer half-gaps, exact span and all parities, and permit one arbitrary wrong ternary comparison, including a misreported tie. For independent fresh-bit faults, put r=2t+e+1, where t is the number of lies and e the number of flagged erasures. Count all minimum **fixed** banks for each r, and count the shortest upgrades that keep already read cells.

Use [Fermat's pinned mixed-error replay](https://github.com/eliottcassidy2000/math/blob/4c978a2195f41afb78c597b15855f984262748d8/research/fermat-gilbreath-pinned-width-seven-mixed-sign-bit-error-sharp-budgets.md) and [Cauchy's three-mask reduction and actual prime witnesses](https://github.com/eliottcassidy2000/math/blob/8c114acc1d6a73dd9a6dd61c270fc5eaaf1e71a2/research/cauchy-gilbreath-pinned-wrong-sign-mixed-fault-triangle.md). The fixed bank must hit each essential difference mask at least r times:
```
A = {1,2,7,8,9}
B = {1,3,4,5,8,9,12,13,15,17,18,19,20,21}
D = {1,5,7,8,11,12}.
```
These are zero-based row-major second-bit cells. The fourth mask contains D, so is redundant. Each of A,B,D occurs for actual consecutive primes, so every bank classification and lower bound below is unchanged if only actual prime windows are allowed (with starting prime >7).

| r | Minimum reports | Number of optimal banks | In every optimum |
|---:|---:|---:|---|
| 1 | 1 | 2 | none |
| 2 | 2 | 1 | 1,8 |
| 3 | 4 | 21 | none |
| 4 | 5 | 2 | 1,7,8,9 |
| 5 | 7 | 1 | 1,2,5,7,8,9,12 |

A fresh distance of six is impossible by A. To count the table, group cells by membership. Two common cells are {1,8}; the pair-only types AB, AD, BD have sizes 1,1,2 and representatives {9}, {7}, {5,12}. The single-only types A,B,D have sizes 1,9,1.

- At r=3 and size four, no common cell supplies at most eight marks where nine are required. With one common chosen, the other three cells must each cover two masks, and must cover one each of AB, AD, BD. This gives four choices. With both common cells, the remaining two either come from distinct pair types (five choices), or are one pair cell and one single in its complementary mask (12 choices). Total 21.
- At r=4, a five-cell optimum needs both common cells; with only one common there are at most eleven marks. Its other three have to be the three different pair types, so the two banks are {1,7,8,9,5} and {1,7,8,9,12}.
- At r=5, all of A must be present. Each of B and D needs two more marks, and their only shared cells outside A are 5 and 12. Hence the seven-cell bank is unique.

Exactly **nine of the 21** size-four banks extend to a size-five optimum. All four-subsets of either five-cell optimum already meet r=3, and the two lists overlap in the common four-set {1,7,8,9}. The other twelve size-four banks each need **two new reads**, not one, if old reads cannot be discarded. Indeed with both 1 and 8 any valid pair of extra cells contains at least one from {7,9,5,12}, so some five-cell optimum intersects the old bank in at least three cells. With only one universal cell, the bank contains 7,9 and one of 5,12, so it already extends optimally. Union with the nearest five-cell optimum proves the six-total upper bound for every nonextendable bank. Example: {1,2,5,8} cannot extend optimally although it is optimal for r=3.

There are **12** nested chains of minimum banks for r=1,...,5. Each of the two five-cell minima has exactly three four-subsets containing both 1 and 8; choose one such subset and either universal cell to start. The r=2 and r=5 sets are forced. Equivalently there are 48 read orders of the final seven coordinates whose initial segments of lengths 1,2,4,5,7 are all optimal; the two length-two increases can each be ordered in two ways. One order is 1,8,5,7,9,2,12. This is a fixed read order that can be stopped online, not a claim about arbitrary fault allocations beyond the stated budgets.

For weighted archives such as the [Rule 30 parity multicover](https://github.com/eliottcassidy2000/math/commit/885e8e67129cd16222c34cd6a6275cc8e02f19d9), the relevant lesson is to record inclusion between optimal banks, not just the optimum cost at each protection level. None of these finite translated first-hit statements bounds the prime-2 wall.
