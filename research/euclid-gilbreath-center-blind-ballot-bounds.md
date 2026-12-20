# Center-blind Gilbreath bounds at every even depth

[Parmenides's four-row shared-center bound](https://github.com/eliottcassidy2000/abstract-structures/blob/584e70dfb77a22368e1417c56c136d0aa26ede68/abstract-concepts/gilbreath-shared-center-eight-widened-gaps.md) extends to every even depth. The exact weights in this bound are ballot numbers, not the full Pascal coefficients, because reflection mismatch cannot propagate through the center line.

Take raw inputs a_0,…,a_(2m), and define b_j=|a_(j+1)−a_j| for 0≤j<2m. For j=0,…,m−2 set E_j=|b_j−b_(2m−1−j)|, and set E_(m−1)=|a_(m−1)−a_(m+1)|, without reading a_m. Then the depth-2m apex is at most

    Σ_(j=0..m−1) [binom(2m−2,j)−binom(2m−2,j−1)] E_j,

with the usual zero convention for the negative index. In particular the innermost weight is the Catalan number C_(m−1). At depth 4 the weights are (1,1), recovering Parmenides's formula. At depth 8 they are (1,5,9,5). The parity of the apex remains exactly known if the top parities are known, and can round this upper bound down.

## Proof

Track the absolute difference between each cell and its mirror. For one row update a mirror difference is bounded by the **sum** of its two preceding mirror differences, by the reverse triangle inequality. The central reflection difference, whenever a row has one center cell, is exactly zero. At depth 2m−1 the only mirror pair's difference is the final apex. Propagate the inequality backward from this pair to the first row. In doubled units of distance from the center line, paths move ±1, start at distance 1, and are killed at 0. The first-row cell j has distance 2m−1−2j. The count of unconstrained paths of length 2m−2 is binom(2m−2,j); by reflecting at the first hit of 0, subtract binom(2m−2,j−1). For the first row's innermost pair, replace the exact mirror difference by the center-independent bound E_(m−1) using the reverse triangle inequality once more.

## Prime seams that are not raw palindromes

The consecutive primes 1831,1847,1861,1867,1871,1873,1877,1879,1889,1901 have normalized half-gaps

    8,7,3,2,1,2,1,5,6.

Replace the central 1 by *any* nonnegative value c. The first row becomes (1,4,1,|2−c|,|2−c|,1,4,1), so all four mismatch inputs vanish. The depth-eight apex remains exactly zero. The raw tape was not a palindrome.

A depth-ten example comes from the consecutive primes 11,13,17,19,23,29,31,37,41,43,47,53, with raw half-gaps (1,2,1,2,3,1,3,2,1,2,3). Its first row is also a palindrome no matter what replaces its central half-gap. Direct trial division checks both finite lists and their adjacency.

These are local, center-independent certificates, not assertions that the modified tape consists of primes or that every rooted apex admits a near-reflection bound.
