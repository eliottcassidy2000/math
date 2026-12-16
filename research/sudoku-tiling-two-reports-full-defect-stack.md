# Two 20-valued reports recover every named Sudoku fault, and three leave exactly 169 stack reports

Use the [20-report tiling dictionary](https://github.com/eliottcassidy2000/math/blob/428fc2efe758c064de5d80fe29445a0d55d84707/research/sudoku-tiling-six-bit-dictionary-and-20-to-32-composition.md) with one gauge fixed throughout a stack. Encode clean as 00. The three triple marks are 01,10,11. Complement C toggles both bits in every fiber. Reflection R interchanges 01 and 10 in the first two fibers only. The earlier [six/ten/twelve read theorem](https://github.com/eliottcassidy2000/math/blob/887772c5c2bf4aa0fbec0690facd1b22cc746c71/research/sudoku-tiling-reports-six-ten-twelve-sharp-stack-budgets.md) detects legality; the new target is the **named pattern of all nine faults**, without a wrong reply unless stated otherwise.

## Two reads per stack recover its whole named pattern

Each fiber in a stack is either (00,00,00), or an ordered permutation of the three different triple marks across the columns, by box conservation. Suppose two stack realizations give the same reports in two distinct columns but disagree on whether some named fiber is active. In that fiber the clean realization contributes 00 in both columns; only C or CR can send it to a nonzero mark, and both send it to 11. The other realization would then have repeated the same triple mark twice in the stack, impossible. This argument works simultaneously for every fiber. Thus six reads recover the named defect pattern on the whole board, as well as testing legality. Six is necessary already for legality. The explicit decoder simply compares the three independently allowed fiber patterns against the two report orbits; bitwise, a fiber is inactive iff both reports admit 00 there, since a shared 11 could occur in at most one column.


## Full-stack census: the joint quotient has 169 reports

There are exactly 7³=343 fine configurations of a stack: each fiber independently is all clean or any of the six permutations of triple marks. All are physically attainable, by replacing high digits in the cyclic Sudoku construction with the chosen permutation separately in each stack-residue, permuting entries only within a fixed row and box. Take one report in each of the three columns, with a common gauge.

The legal activity pattern is fixed by the preceding two-column argument. If some fiber is inactive, no column may use C to relate two valid configurations with the same reports. The same is true for an all-active stack unless a complement operation can be applied to both columns bearing 01 and 10 in the third fiber: to stay a permutation there, either both of those marks are swapped or neither is. They must both avoid 11 in the first two fibers as well, because C would turn a 11 there into 00 independently of R. This is possible precisely when the three 11 positions coincide. Complement on these two columns then changes the third fiber and can be chosen independently of reflection.

For reflection alone, each active reflected fiber can either swap its 01 and 10 positions or keep them, with the same choice across both positions. If both reflected fibers are active these two position pairs overlap, so their swaps must agree. If neither is active, reflection does nothing. If either is active, there are exactly two fine configurations related by reflection, including the original. Together:
- Exactly 7 fine configurations (neither reflected fiber active) give singleton fibers of the report.
- Exactly 24 fine configurations (all active, common 11 position: three positions and two permutations per fiber) give six four-element report fibers.
- The remaining 312 fine configurations give 156 doubletons.

Thus all three reports have 169 joint outcomes. They do not recover the full stack label despite determining all named defect flags. When a complement move is possible it is coupled across two columns: a product of independent one-column complement quotients would not explain the census.
