# The exact one-mark price diagram for two unequal Lucas paths

Take two independent serial paths of prices A≥B>0 under a shared budget of e lies. At most one additional internal mark may split either path into two arbitrary positive pieces. Use the [adaptive surcharge theorem](https://github.com/eliottcassidy2000/math/commit/cf4e0ee172822c66df1375e61a7ba85a28f062d9) for disjoint primitive parity reads: for available piece prices w sorted largest first, the worst adaptive cost is (e+1)(A+B)+eD, where D=max_i(w_i−sum_(j>i) w_j). This extends the [equal-price shared-mark result](https://github.com/eliottcassidy2000/abstract-structures/commit/c9ba5a16bfbb116b8c8b0a68f1559887ba97eae2).

For r=A/B the exact optimized D/B is:
```
r in [1,4/3]       1/3
     [4/3,3/2]     r−1
     [3/2,5/2]     1/2
     [5/2,4]       (r−1)/3
     [4,6]         1
     [6,infinity)  r/3−1
```
For r≤3/2 split the cheaper path in ratio 1:2. Above 3/2 an optimal split is on the expensive path, whose smaller piece can have price B/2, (A−B)/3, B, or A/3 in the four successive regimes. Ties at boundaries are harmless. With positive integer piece prices and at most one mark the optimized surcharge per lie is exactly ceil(D). For A=8,B=3 the real optimum is 5/3, attained by (19/3,3,5/3). The suffix lower bound 11/7 is strictly smaller and unattainable.

## Why these are all six regimes

Splitting B leaves A largest, so the best surcharge is max(A−B,B/3) by the two-piece comparison. For splitting A write its pieces A−x and x, 0≤x≤A/2. There are three possible price orders:
```
A−x ≥ B ≥ x:  max(A−B−2x, B−x, x)
B ≥ A−x ≥ x:  max(A−2x, x)
A−x ≥ x ≥ B:  max(A−B−2x, x−B, B).
```
Minimize each maximum on its interval. In the first line the unconstrained crossing is max((A−B)/3,B/2); in the second it is A/3; in the third the two nonconstant terms cross at A/3, with the floor B. Clamp these to the respective intervals. Comparing with the cheaper-path split gives the table. For the integer result test feasibility with an integer D: every interval has integer upper endpoint except possibly A/2. The new lower bounds from the maxima are integer or half-integer; if A is odd, none of the half-integer lower bounds can equal A/2, since D≥1 and B≥1. Thus every feasible interval contains an integer point, giving the ceiling claim.

An exact replay checked the real formula in 1,215 rational-ratio cases with integer A,B by scanning all splits in units of 1/6 (the denominators in the candidate splits divide six). The integer ceiling formula was separately checked for B≤60 and B≤A≤9B.

## Exact feasibility with arbitrary many marks and unequal prices

Here is a finite decision procedure at a proposed surcharge D>0 for real or integer price pieces. Build pieces from cheapest to most expensive, so a new piece may cost at most D plus the total S already built. It is not necessary to impose this order during the search: any order satisfying that bound can be sorted by swapping adjacent inverted prices, and each swap preserves the bound on both swapped prices.

Enumerate words of path labels of length at most k+h for k existing paths and h available marks. Along a word, make each piece as large as possible: the smaller of the remaining price on that path and D+S. Skip a requested path if already exhausted. This greedy rule is exact for a fixed label word: inductively its amount paid on **each path** dominates that of every feasible allocation with that word. For the next path the cumulative payment changes by `u → min(W,u+D+S)`, monotone in both u and S; other coordinates are unchanged. After enumerating the words, some greedy run exhausts the paths iff the surcharge is feasible. This gives an explicit finite search for arbitrary width budgets and removes the need to guess a geometric split or integer partition. It may be exponential in the mark budget; it is an exact model calculation, not an assertion about physically priced prime queries.
