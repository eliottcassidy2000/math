# Two-sided shadow bounds for robust crown banks

The [eleven-wheel rigidity calculation](https://github.com/eliottcassidy2000/math/blob/577a3947347771358ea72ea0b7bfbe671da11906/research/gilbreath-crown-eleven-wheel-exact-witt-rigidity.md) keeps lower and upper shadows separate. Combining their chain budgets gives a uniform upper bound for any number of directed witnesses. In particular it sharpens the [shortening-only bound of 262 on thirteen wheels](https://github.com/eliottcassidy2000/math/blob/1d2c70f7713a3a36adaa68b485a2c324b5c2cec2/research/gilbreath-crown-twelve-wheel-132-extended-witt.md) to **228**.

Let the support family on n wheel coordinates have |F−G|≥d for distinct ordered rows. Set r=d−1, m=floor(n/2). For banks of at least two rows,
```
number of rows ≤ floor( 2·binom(n,m) /
               (binom(m+r,r)+binom(n−m+r,r)) ).
```
For d=2 this simplifies to floor(2·binom(n,m)/(n+2)). At n=13 the integer bound is 228. It is not asserted to be attained. At even n=2m, attaining the unrounded bound is equivalent to a Steiner S(m−r,m,2m), in the nontrivial range 1≤d≤m. This explains structurally why the extended Witt geometry gives equality at twelve wheels, rather than just furnishing a lower bound.

Take every subset obtained by deleting r points from a support F. Together these form an antichain with no duplicates: if one trimmed row is contained in another then F lies in the second original row except for at most r points. Trims of one row have equal cardinality and are distinct. A random maximal chain thus gives
```
sum_F binom(|F|,r) / binom(n, |F|−r) ≤ 1.
```
Apply it again after complementing every row. For a support of size w the sum of the two contributions is exactly
```
[binom(n−w+r,r) + binom(w+r,r)] / binom(n,w).
```
The numerator is symmetric and discretely convex in w (successive differences of a binomial coefficient increase); the denominator is largest in the middle. Hence the ratio is minimized at m or n−m. This proves the uniform bound without supposing constant weights.

At even n, the middle is unique because the denominator has a strict maximum there and the numerator is positive. Unrounded equality forces all supports to have size m and their lower shadows to exhaust the level m−r. Those shadows contain no repeats, which is exactly the stated Steiner condition. Conversely such a design has disjoint lower shadows and therefore d directed witnesses each way. The special case d=1 recovers the antichain bound underlying the [crown compiler](https://github.com/eliottcassidy2000/math/blob/e1bdf9179107565489623245474e8de37bc7623a/research/gilbreath-crown-compiler-sharp-robust-prime-budgets.md). For (n) odd, both middle layers are possible in this calculation; the sharper eleven-coordinate obstruction needs the *relative* position of the two shadow families, not their summed chain weights. This is consistent with the [marked Fano incidence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/farey-fano-batch-xor-and-marked-k4-cut-code.md): combining budgets loses which incidences realize them.

These are budgets for the disjoint-tile compiler, not results on arbitrary wheel layouts or actual prime runs.
