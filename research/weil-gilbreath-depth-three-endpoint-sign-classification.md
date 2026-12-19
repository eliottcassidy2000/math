# Exactly when the depth-three Gilbreath cell is an endpoint comparison mod 3

In the prime-power endpoint transport from [the pinned-path note](./weil-wired-path-binomial-product-frontier.md), a common sign across each layer is sufficient. At depth three, it is also necessary as a linear identity on a strict sign chamber. The sign information is not a correction one can discard on actual primes.

Write the top four half-gaps as a,b,c,d. Let s_0,s_1,s_2 be the signs of b−a,c−b,d−c and t_0,t_1 the signs of the two adjacent differences in the first folded row. Finally let u be the sign of the last difference. In a frozen chamber the depth-three cell is a linear form. After removing the common factor u, its coefficients of b and c are

    t_1 s_1 + t_0 s_1 + t_0 s_0,
    −t_1 s_2 − t_1 s_1 − t_0 s_1.

A sum of three signs vanishes mod 3 iff the three signs coincide. If t_0≠t_1, both middle coefficients survive. If t_0=t_1, the number of surviving coefficients is exactly the number of s_0,s_2 differing from s_1. Consequently an endpoint-only formula holds exactly when t_0=t_1 and s_0=s_1=s_2; in that case the value is ±(d−a) mod 3. For any strict nonempty chamber these coefficients really matter over integer inputs: it is an open rational cone. Pick an integral point in its interior and add sufficiently large multiples of three times that point to a prescribed residue vector, staying in the chamber and preserving all residues. This is not a prime-realization argument. Weak uniformity (each row comparison has one direction after choosing signs for zeros) also suffices, but the necessity statement is for a strict chamber.

## Actual prime replay

Take the odd primes from 3 through 15,485,863, inclusive, and slide across 999,995 windows of four consecutive half-gaps. Exactly 53,894 windows meet the weak uniform test, including 14,489 strict ones. For testing divisibility by 3, ignoring all signs and testing d−a produces 234,549 false positives and 231,880 false negatives; each type has a longest consecutive streak of 11 in this prefix. The first false positive uses primes 3,5,7,11,13 (half-gaps 1,1,2,1 and actual cell 1); the first false negative uses 5,7,11,13,17 (1,2,1,2 and actual cell 0). Excluding the first case because its first prime is 3 does not change the issue. These are finite counts, not estimates for future runs.

Replay: sieve all odds through the endpoint (strike odd multiples beginning at p^2); list successive odd-prime half-gaps. For each window compute r=(b−a,c−b,d−c), B_i=|r_i|, and s=(B_1−B_0,B_2−B_1). The cell is ||s_1|−|s_0||. A row is weakly uniform if every coordinate is nonnegative or every coordinate is nonpositive, and strictly uniform if all are positive or all negative. Count the two mismatches by comparing d−a mod 3 with the actual cell mod 3. No mismatch occurs on the weakly uniform windows.

The older [mod-3 depth-two clock](./weil-gilbreath-mod3-depth-two-first-hit-automaton.md) keeps just enough sign data for one row earlier. The [frozen-chamber lift](./gilbreath-frozen-sign-chambers-admissible-prime-gap-lift.md) separates admissible tapes from actual consecutive primes. The [tree corridor covariance](https://github.com/eliottcassidy2000/abstract-structures/blob/a1d643127bd4e65d25184440bef10138494a8d91/concepts/local-update-global-read/named-page-tree-corridor-sharp-decay.md) has a unique route preserving the endpoint sign, while a depth-three difference cone has several routes whose signs must combine. Its decay law is not a bound on this sign problem.
