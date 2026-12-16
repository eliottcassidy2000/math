# Sharp first corruption of the Sudoku polynomial separator

In the [mod-9 shadow](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md), every integer-polynomial column sum is tested modulo 9. The [all-prime extension](https://github.com/eliottcassidy2000/math/blob/d73bdc1eb898bdd1d58268a2f3a7ad9aa0aeb431/research/sudoku-polynomial-moment-ghosts-all-odd-primes.md) similarly tests mod p². Here are sharp thresholds even when *every row and box is valid*.

## Sharp corruption at p=3

At least three columns must be bad. In one mod-3 residue class, every bad column has a multiplicity offset that is a permutation of (2,−1,−1). Each symbol occurs nine times in the whole board because all rows are legal. Thus for a residue class with any bad column its offsets must sum to zero, and one or two vectors of that form cannot sum to zero. A bad column takes at least two physical edits from a valid Sudoku, because at least two formerly present symbols must be removed. This gives at least six changed cells.

Both bounds are attained. Use rows r=3i+j, columns c=3k+l, and the full Sudoku
    B[r,c] = (j+k mod 3) + 3(i+l mod 3).
Each row, column and box visits all pairs of digits once. In each of rows 0,3,6 replace the first three cells by (0,3,6). This permutes that slice of the row and the cells within its box. The first three columns thereby replace one full residue-0 fiber by a triple, with repeated symbols 0,3,6 respectively. They pass every polynomial test mod 9. All other columns are unaltered. Exactly six entries changed.

## Why 3 is exceptional

For every prime p≥5, the sharp minima on a p²-symbol board are instead two bad columns and four changed cells. One bad column alone cannot preserve the global symbol totals (any change of multiplicity somewhere must be compensated elsewhere). One changed entry in a column cannot pass all mod-p² tests: residue-class counts detect a changed low digit, and the first moment in that class detects a changed high digit. Hence at least four cells must move.

Use the same explicit B with 3 replaced by p, but globally interchange high digits 2 and 3 only on symbols of low digit zero. In rows 0 and 2p, the high digits in columns 0 and 1 are then respectively (0,1) and (3,2). Swap those two entries within each of the two rows. Both swaps stay inside their own boxes. In either affected column the two changes have the same low digit and opposite high-digit displacements. These preserve the entire mod-p² polynomial report by Taylor expansion. Neither modified column is legal: the two new high digits were already present there. Every other column is legal.

## A mod-27 repair for the p=3 board

For r=0,1,2 put E_r(x)=1−(x−r)^18. This is the exact mod-27 indicator for x≡r mod 3, since units raised to 18 equal 1 and nonunits to 18 equal 0. If mod-9 polynomial checks already pass, the only possible defect inside a fiber is a triple. Now
    sum E_r(x)(x−r)² = 9 sum over this fiber of its high digits squared (mod 27).
It is 18 for a distinct triple, 0 for a repeated triple. This is one *targeted* extra 3-adic digit, not an arbitrarily large bank of mod-9 moments. The three targeted tests can even be summed over the integers after decoding their pass/fail outcomes. On unrestricted integer bands the [Sudoku offset mechanism](https://github.com/archie-mckenzie/subexponential-sudoku/blob/main/docs/offset-algorithm.md) instead keeps the norm as an integer from the beginning.

Compare the [square-sum pair ladder](https://github.com/eliottcassidy2000/math/blob/b07f5ab23369796ae7a2296de2d665d165e277db/research/seven-twenty-one-sixty-three-ladder-square-sum-quadratic-fence.md): there too an extra 3-adic read can be decisive, but it controls an actual square root, not a column multiset. Here the precise structural transition is three defects on the 3-clock versus a two-sided balanced trade for every larger prime. The cutoff comes from *global symbol conservation plus local moment cancellation*, not from raw dimensions.
