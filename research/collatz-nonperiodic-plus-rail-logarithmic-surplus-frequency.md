# A nonperiodic positive Collatz orbit must spend almost all time above a logarithmic coefficient guard

Let n_j be the +1 shortcut orbit of a positive integer n (halve an even, and send an odd to (3n+1)/2). Let o_j count the odd steps before time j, and X_j=o_j−j log(2)/log(3) as in the [marked signed-table construction](https://github.com/eliottcassidy2000/math/blob/f2445d50c8b2b1bd941048a47b325ad17657e4e7/research/collatz-signed-odd-table-gluing-and-sharp-first-crossing-carry.md). Suppose the orbit is not eventually periodic. **No coefficient-survival hypothesis is needed.** For any 0<=beta<8/9,
```
#{1<=j<=J : X_j <= beta log_3(j)} = O_n(J^(beta+1/9)).
```
Thus all but a density-zero set of prefixes have coefficient multiplier greater than j^beta. More generally, for any positive A and any J, at most O_n(A J^(1/9)) prefixes through J have multiplier 3^X_j <= A. This is a condition on every possible divergent +1 trajectory, not a proof that no such trajectory exists.

## Normalize the actual height, then charge distinct odd positions

Put P_j=3^(−X_j)n_j. The even step leaves P unchanged. At an odd step its ratio is exactly
```
P_(j+1)/P_j = 1 + 1/(3 n_j).
```
Since the orbit does not repeat, the odd values in that product are distinct. After the first odd step all values are prime to 3: the odd shortcut is 2 mod 3 and halving a nonzero class preserves nonzeroness. Except for the first odd value, the odd values are therefore in the two classes 1,5 mod 6. For any k distinct such values the largest possible harmonic sum uses the k smallest candidates. Their harmonic sum is (1/3) log(k+1)+O(1), by summing the two progressions. The one possible initial exception contributes at most one. Hence
```
log P_j <= log n + (1/9) log(o_j+1) + O(1)
P_j <= C n (j+1)^(1/9)
```
with an absolute C. This is a height budget for the multiplicatively normalized orbit, not an arithmetic independence assumption on the parities.

If a prefix through J has multiplier at most A, its actual n_j is at most C n A (J+1)^(1/9). Distinct prefixes have distinct positive integer heights, so this bounds how many such prefixes fit. Setting A=J^beta gives the first estimate. In particular the maximum surplus through J is at least (8/9)log_3 J−O_n(1), and the weaker bounded-strip exclusion follows without an assumption about first-crossing words. The unbounded +1 alternative is essential: a known periodic orbit violates the premise. On the −1 side the sign of the normalized carry gives the stronger [exact summability budget](https://github.com/eliottcassidy2000/math/blob/a1e75e57bc9dec5f9ed784288138c378388edfd8/research/collatz-minus-rail-exact-reciprocal-multiplier-budget.md) instead.

Cross-topic moves: [distinct partner pools](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/partner-pooling-feedback-and-calibration-covariance.md) charge a partner once before pooling; [weighted row capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) replaces the whole sum by its worst prefix of available labels; [the actual signed guard](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/signed-diagonals-and-collatz-rails.md) distinguishes integer states from merely valid residues.
